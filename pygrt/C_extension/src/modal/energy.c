/**
 * @file   energy.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-07
 * 
 * 根据每层界面波场振幅，计算能量积分和群速度
 * 
 */

/*
 * 单层能量积分，z 自层顶向下，H 为层厚，撇号表示对 z 求导
 * 上行 U 取 s = -1，以层底为参考面，下行 D 取 s = +1，以层顶为参考面
 *
 * ========================== Rayleigh 波 (P-SV) ==========================
 *
 *   (J[0], J[1], J[2], J[3], J[4], J[5]) = \int_0^H (q^2, w^2, q*w', w*q', q'^2, w'^2) dz
 *
 * 固体层单向位移 u_s = (q_s,w_s)^T，深度导数矩阵为 L_s，时延矩阵中指数差商的系数为 B_s
 *
 *   u_s' = L_s u_s,    B_s = b I + s L_s,    L_s B_s = -s*a B_s
 *
 *       [     u_U      B_U u_U ]         [     u_D       B_D u_D ]
 *   U = [ L_U u_U    a*B_U u_U ]     D = [ L_D u_D    -a*B_D u_D ]
 *
 * 液体层仅保留 P 波势 P_s，取 b = a，U 和 D 的第一列为 P_s*(k,-s*a,-s*k*a,a^2)^T，第二列为零
 *
 * 层内总场及其深度导数，令 d = a - b
 *
 *   Y(z) = (q,w,q',w')^T = U F(H-z) + D F(z),    F(t) = (f(t),g(t))^T
 *   f(t) = exp(-b*t),    g(t) = (exp(-b*t) - exp(-a*t))/d,    d = 0 时 g(t) = t*f(t)
 *
 * 六个积分取自同一矩阵，T 表示普通转置
 *
 *   \int_0^H Y(z) Y(z)^T dz = U G U^T + D G D^T + U K D^T + D K U^T
 *
 * 同向项 G 和反向项 K 均为对称矩阵，令 x = d*H,    phi(x) = (1 - exp(-x))/x
 *
 *   G = \int_0^H F(t) F(t)^T dt                  K = \int_0^H F(t) F(H-t)^T dt
 *   G00 = H*phi(2*b*H)                           K00 = H*f(H)
 *   G01 = (G00 - f(H)*g(H))/(a+b)                K01 = H*K00*(1 - phi(x))/x
 *   G11 = (G01 - g(H)^2/2)/a                     K11 = H^2*K00*(1 + exp(-x) - 2*phi(x))/x^2
 *
 *   x = 0 时 phi(0) = 1,    K01 = H*K00/2,    K11 = H^2*K00/6
 *
 * ============================= Love 波 (SH) =============================
 *
 *   v(z)  =   v_U*f(H-z) + v_D*f(z),    f(t) = exp(-b*t)
 *   v'(z) = b*v_U*f(H-z) - b*v_D*f(z)
 *
 *   F = H*phi(2*b*H),    G = H*f(H)
 *   J[0] = \int_0^H v^2 dz  =      F*(v_U^2 + v_D^2) + 2*G*v_U*v_D
 *   J[1] = \int_0^H v'^2 dz = b^2*(F*(v_U^2 + v_D^2) - 2*G*v_U*v_D)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "grt/dynamic/layer.h"

#include "grt/common/matrix.h"
#include "grt/common/model.h"
#include "grt/common/const.h"
#include "grt/common/util.h"

#include "grt/modal/secular.h"
#include "grt/modal/energy.h"

/** 由 (q,w,q',w') 的双线性积取六个独立积分，使用普通转置 */
static const int row_index[6] = {0, 1, 0, 1, 2, 3};
static const int col_index[6] = {0, 1, 3, 2, 2, 3};

/** 单向场表示为 C*(f,g)^T，f=exp(-bt)，g=(exp(-bt)-exp(-at))/(a-b) */
static void field_coefficients(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, const cplx_t u[2], cplx_t C[4][2])
{
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    if(mstat->mod1d->isLiquid[iy]){
        C[0][0] = mstat->k*u[0];
        C[1][0] = -s*lay->a*u[0];
        C[2][0] = mstat->k*C[1][0];
        C[3][0] = lay->a*lay->a*u[0];
        return;
    }
    cplx_t B[2][2], L[2][2], v[2], dz[2];
    grt_get_layer_depth_derivative_PSV(mstat, iy, s, L);
    grt_get_layer_delay_coef_PSV(mstat, iy, s, B);
    grt_cmat_vec_mul(2, B, u, v);
    grt_cmat_vec_mul(2, L, u, dz);
    for(int i = 0; i < 2; ++i){
        C[i][0]   = u[i];     C[i][1]   = v[i];
        C[i+2][0] = dz[i];    C[i+2][1] = -s*lay->a*v[i];
    }
}

/** 薄层以中点为原点，先将上下行合成为总场，再逐项积分，避免两个大积分相减 */
static void thin_integrals(cplx_t a, cplx_t b, cplx_t d, real_t H, const cplx_t U[4][2], const cplx_t D[4][2], cplx_t J[6])
{
    const real_t h = H*0.5;
    cplx_t f = exp(-b*h);
    cplx_t g = f*h*grt_exp_integral(d*h);
    // |ah| 和 |bh| 不超过 0.5，保留至 18 阶
    enum { N = 19 };
    cplx_t y[N][4];
    for(int n = 0; n < N; ++n){
        real_t sign = (n % 2 == 0) ? 1.0 : -1.0;
        for(int i = 0; i < 4; ++i){
            y[n][i] = (D[i][0] + sign*U[i][0])*f + (D[i][1] + sign*U[i][1])*g;
        }
        // f'=-bf，g'=f-ag
        g = (f - a*g)*h/(n+1);
        f = -b*f*h/(n+1);
    }
    for(int j = 0; j < 6; ++j){
        cplx_t sum = 0.0;
        for(int n = 0; n < N; ++n){
            cplx_t v = 0.0;
            for(int m = n%2; m < N; m += 2){
                v += y[m][col_index[j]]/(n+m+1);
            }
            sum += y[n][row_index[j]]*v;
        }
        J[j] = H*sum;
    }
}

/** 上下行交叉项，x=(a-b)H，两个差商在零点分别等于 1/2 和 1/6 */
static void cross_integrals(cplx_t x, real_t H, cplx_t f, cplx_t K[2][2])
{
    cplx_t phi2, phi3;
    if(cabs(x) < 1.0){
        cplx_t term = 0.5;
        phi2 = term;
        phi3 = term/3.0;
        for(int n = 1; n <= 18; ++n){
            term *= -x/(n+2);
            phi2 += term;
            phi3 += term*(n+1)/(n+3);
        }
    } else {
        cplx_t phi1 = grt_exp_integral(x);
        phi2 = (1.0 - phi1)/x;
        phi3 = (1.0 + exp(-x) - 2.0*phi1)/(x*x);
    }
    K[0][0] = H*f;
    K[0][1] = K[1][0] = H*H*f*phi2;
    K[1][1] = H*H*H*f*phi3;
}

/** 单层解析积分，H<0 只保留半空间衰减方向 */
static void energy_integrals_single_layer_Rayl(const MODEL1D_STATE *mstat, size_t iy, real_t H, const cplx_t up[2], const cplx_t down[2], cplx_t J[6])
{
    cplx_t U[4][2] = {0}, D[4][2] = {0};
    field_coefficients(mstat, iy, WAVE_UP, up, U);
    field_coefficients(mstat, iy, WAVE_DOWN, down, D);
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    cplx_t a = lay->a;
    cplx_t b = mstat->mod1d->isLiquid[iy] ? a : lay->b;
    cplx_t d = lay->d;
    if(H >= 0.0 && fmax(cabs(a), cabs(b))*H <= 1.0){
        thin_integrals(a, b, d, H, U, D, J);
        return;
    }

    cplx_t G[2][2] = {0}, K[2][2] = {0};
    if(H < 0.0){
        G[0][0] = 0.5/b;
        if(!mstat->mod1d->isLiquid[iy]){
            G[0][1] = G[1][0] = G[0][0]/(a+b);
            G[1][1] = G[0][1]/a;
        }
    } else {
        cplx_t f = exp(-b*H);
        G[0][0] = H*grt_exp_integral(2.0*b*H);
        K[0][0] = H*f;
        if(!mstat->mod1d->isLiquid[iy]){
            if(cabs(a)*H < 0.5 || cabs(a+b)*H < 0.5){
                // 临界点附近，薄层已单独处理，此处 |(a-b)H| 不小
                cplx_t mixed = H*grt_exp_integral((a+b)*H);
                G[0][1] = (G[0][0] - mixed)/d;
                G[1][1] = (G[0][0] - 2.0*mixed + H*grt_exp_integral(2.0*a*H))/(d*d);
            } else {
                // 积分 (fg)' 和 (g^2)'，避免近重根的二阶差分
                cplx_t g = f*H*grt_exp_integral(d*H);
                G[0][1] = (G[0][0] - f*g)/(a+b);
                G[1][1] = (G[0][1] - 0.5*g*g)/a;
            }
            G[1][0] = G[0][1];
            cross_integrals(d*H, H, f, K);
        }
    }

    // 同向项用 G，反向项用 K，所有积分共用同一对矩阵
    for(int j = 0; j < 6; ++j){
        int r = row_index[j];
        int c = col_index[j];
        J[j] = 0.0;
        for(int m = 0; m < 2; ++m){
            for(int n = 0; n < 2; ++n){
                J[j] += G[m][n]*(U[r][m]*U[c][n] + D[r][m]*D[c][n])
                      + K[m][n]*(U[r][m]*D[c][n] + D[r][m]*U[c][n]);
            }
        }
    }
}

/**
 * Love 波位移及深度导数的平方积分，使用普通乘积
 * @param[in]  b     S 波垂向衰减系数
 * @param[in]  H     积分厚度，负值表示半空间
 * @param[in]  up    底部上行位移
 * @param[in]  down  顶部下行位移
 * @param[out] J     v^2 和 (dv/dz)^2 的积分
 */
static void energy_integrals_single_layer_Love(cplx_t b, real_t H, cplx_t up, cplx_t down, cplx_t J[2])
{
    if(H < 0.0){
        // 半空间只有一个衰减方向，非衰减的非零波场没有有限能量
        if(creal(b) <= 0.0){
            GRTRaiseError("A Love mode must decay in the halfspace.");
        }
        cplx_t amp = 0.5*(up*up + down*down);
        J[0] = amp/b;
        J[1] = amp*b;
        return;
    }

    cplx_t x = b*H;
    cplx_t G = H*exp(-x);
    if(cabs(x) < 0.5){
        // F-G = G*(sinh(x)/x-1)，直接展开差值以保留驻波节点附近的低阶项
        cplx_t x2 = x*x;
        cplx_t term = x2/6.0;
        cplx_t diff = term;
        for(int n = 4; n <= 14; n += 2){
            term *= x2/(n*(n+1));
            diff += term;
        }
        cplx_t minus = 0.5*G*diff;
        cplx_t plus = G + minus;
        cplx_t sum2 = GRT_SQUARE(up + down);
        cplx_t diff2 = GRT_SQUARE(up - down);
        J[0] = plus*sum2 + minus*diff2;
        J[1] = b*b*(minus*sum2 + plus*diff2);
    } else {
        cplx_t F = H*grt_exp_integral(2.0*x);
        cplx_t same = F*(up*up + down*down);
        cplx_t cross = 2.0*G*up*down;
        J[0] = same + cross;
        J[1] = b*b*(same - cross);
    }
}


/**
 * 计算某层的 Love 波相速度敏感核表达式中的分子项
 * 
 * @param[in]     rho           密度
 * @param[in]     omega         圆频率
 * @param[in]     k             本征波数
 * @param[in]     mu            拉梅常数 mu
 * @param[in]     sub_egyint    2 个积分子项结果
 * @param[out]    K             敏感核
 * 
 */
static void phase_sensitivity_numerator_single_layer_Love(
    const real_t rho, const real_t omega, const real_t k, const cplx_t mu, const cplx_t sub_egyint[2], cplx_t K[GRT_SNSTVTY_MAX])
{
    cplx_t K_mu, K_rho;
    
    K_mu = mu * (k*k * sub_egyint[0] + sub_egyint[1]);
    K_rho = - rho * GRT_SQUARE(omega) * sub_egyint[0];

    K[0] = 0.0;
    // K_beta
    K[1] = 2.0 * K_mu;
    // K_rho'
    K[2] = K_mu + K_rho;
}

/**
 * 计算某层的 Rayleigh 波相速度敏感核表达式中的分子项
 * 
 * @param[in]     rho           密度
 * @param[in]     omega         圆频率
 * @param[in]     k             本征波数
 * @param[in]     lambda        拉梅常数 lambda
 * @param[in]     mu            拉梅常数 mu
 * @param[in]     sub_egyint    6 个积分子项结果
 * @param[out]    K             敏感核
 * 
 */
static void phase_sensitivity_numerator_single_layer_Rayl(
    const real_t rho, const real_t omega, const real_t k, const cplx_t lambda, const cplx_t mu, const cplx_t sub_egyint[6], cplx_t K[GRT_SNSTVTY_MAX])
{
    cplx_t K_lam, K_mu, K_rho;
    real_t kk = k*k;

    // 直接保留体积应变平方积分，避免 lambda=0 时再除以 lambda
    cplx_t dilation = kk*sub_egyint[0] - 2.0*k*sub_egyint[2] + sub_egyint[5];
    K_lam = lambda*dilation;
    K_mu = mu * ( kk*sub_egyint[1] + 2.0*k*sub_egyint[3] + sub_egyint[4] + 2.0*kk*sub_egyint[0] + 2.0*sub_egyint[5] );
    K_rho = - rho * GRT_SQUARE(omega) * (sub_egyint[0] + sub_egyint[1]);

    // // K_alpha
    K[0] = 2.0 * (lambda + 2.0*mu)*dilation;
    // K_beta
    K[1] = (2.0*K_mu - 4.0*mu*dilation);
    // K_rho'
    K[2] = K_lam + K_mu + K_rho;

    // K_lam
    // K[0] = K_lam;
    // // K_mu
    // K[1] = K_mu;
    // // K_rho
    // K[2] = K_rho;
}



void grt_energy_integrals_Rayl(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_RAYL_DIM], const cplx_t (*wave_above)[GRT_RAYL_DIM],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn)
{
    // 先置零
    memset(eigfn->egyint, 0, sizeof(cplx_t)*GRT_EGYINTS_MAX);

    cplx_t mu = 0.0, lambda = 0.0;
    real_t thk=0.0, rho=0.0;

    // 将每层的能量积分结果累加
    size_t ziref, last_ziref;
    ziref = last_ziref = -1;
    real_t dz=0.0, h=0.0;

    real_t eigenK = creal(mstat->k);
    size_t cpar_nz = eigfnmet->cpar_nz;
    size_t nlay = mstat->mod1d->n;
    bool bottom_halfspace = mstat->mod1d->botbound == GRT_BOUND_HALFSPACE;

    // 如果没有定义cpar系列数组，则表示使用模型数组，
    // 此时要求 cpar_nz == mod1d->n
    if((eigfnmet->cpar_zs==NULL || eigfnmet->cpar_z_irefs==NULL) && eigfnmet->cpar_nz != nlay){
        GRTRaiseError("cpar_xx variables error.\n");
    }

    for(size_t iz = 0; iz < cpar_nz; ++iz){
        ziref = (eigfnmet->cpar_z_irefs != NULL) ? eigfnmet->cpar_z_irefs[iz] : iz;

        // 有限底边界以下没有介质，末行只保留为输出中的占位层
        if((ziref + 1 == nlay) && !bottom_halfspace){
            continue;
        }
        // 应用深度有序的性质
        if(ziref != last_ziref){
            lambda = mstat->layers[ziref].lambda;
            mu = mstat->layers[ziref].mu;
            thk = mstat->mod1d->Thk[ziref];  
            rho = mstat->mod1d->Rho[ziref];

        }

        if(eigfnmet->cpar_zs!=NULL){
            dz = (iz + 1 < cpar_nz) ? eigfnmet->cpar_zs[iz+1] - eigfnmet->cpar_zs[iz] : -1.0;   // 这里负厚度用于表示正无穷
            h = eigfnmet->cpar_zs[iz] - mstat->mod1d->Dep[ziref];
        } else {
            // 模型物理层
            dz = (iz + 1 < cpar_nz) ? mstat->mod1d->Thk[ziref] : -1.0;
            h = 0.0;
        }

        bool top_halfspace = (ziref == 0) && (mstat->mod1d->topbound == GRT_BOUND_HALFSPACE);
        if(!bottom_halfspace && ((dz < 0.0) || (h + dz > thk))){
            dz = thk - h;
        }

        // 将物理层的参考面移动到积分子层两端，半空间不传播反向波
        cplx_t E[2][2], up[2] = {0}, down[2] = {0};
        if(top_halfspace){
            memcpy(up, wave_above[1], sizeof(up));
            dz = -1.0;
        } else {
            grt_get_layer_delay_PSV(mstat, ziref, h, NULL, E);
            grt_cmat_vec_mul(2, E, wave_below[ziref]+2, down);
            if(ziref + 1 < nlay){
                grt_get_layer_delay_PSV(mstat, ziref, fmax(0.0, thk-h-dz), E, NULL);
                grt_cmat_vec_mul(2, E, wave_above[ziref+1], up);
            }
        }
        cplx_t sub_egyint[6];
        energy_integrals_single_layer_Rayl(mstat, ziref, dz, up, down, sub_egyint);

        // I1
        eigfn->egyint[0] += 0.5 * rho * (sub_egyint[0] + sub_egyint[1]);
        // I2
        eigfn->egyint[1] += 0.5 * ((lambda+2.0*mu)*sub_egyint[0] + mu*sub_egyint[1]);
        // I3
        eigfn->egyint[2] += lambda*sub_egyint[2] - mu*sub_egyint[3];
        // I4
        eigfn->egyint[3] += 0.5 * (mu*sub_egyint[4] + (lambda+2.0*mu)*sub_egyint[5]);

        // 计算相速度敏感核
        if(eigfn->csens!=NULL){
            phase_sensitivity_numerator_single_layer_Rayl(rho, creal(mstat->omega), eigenK, lambda, mu, sub_egyint, eigfn->csens[iz]);
            // 去掉系数
            eigfn->csens[iz][0] /= mstat->mod1d->Va[ziref];
            if(mstat->mod1d->isLiquid[ziref]) {
                eigfn->csens[iz][1] = 0.0;
            } else {
                eigfn->csens[iz][1] /= mstat->mod1d->Vb[ziref];
            }
            eigfn->csens[iz][2] /= rho;
        }

        last_ziref = ziref;
    }

    // 修正敏感核系数
    if(eigfn->csens!=NULL){
        cplx_t dom = 4.0*GRT_SQUARE(eigenK)*eigfn->egyint[1] - 2.0*eigenK*eigfn->egyint[2];
        if(dom == 0.0){
            GRTRaiseError("Wrong execution.");
        }
        cplx_t factor = mstat->c_phase / dom;
        for(size_t iz = 0; iz < cpar_nz; ++iz){
            for(int j = 0; j < GRT_SNSTVTY_MAX; ++j){
                eigfn->csens[iz][j] *= factor;
            }
        }
    }

}



void grt_energy_integrals_Love(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_LOVE_DIM], const cplx_t (*wave_above)[GRT_LOVE_DIM],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn)
{
    // 先置零
    memset(eigfn->egyint, 0, sizeof(cplx_t)*GRT_EGYINTS_MAX);

    const MODEL1D *model = mstat->mod1d;
    real_t eigenK = creal(mstat->k);
    size_t cpar_nz = eigfnmet->cpar_nz;
    size_t nlay = mstat->mod1d->n;
    bool bottom_halfspace = mstat->mod1d->botbound == GRT_BOUND_HALFSPACE;

    // 如果没有定义cpar系列数组，则表示使用模型数组，
    // 此时要求 cpar_nz == mod1d->n
    if((eigfnmet->cpar_zs==NULL || eigfnmet->cpar_z_irefs==NULL) && eigfnmet->cpar_nz != nlay){
        GRTRaiseError("cpar_xx variables error.\n");
    }

    for(size_t iz = 0; iz < cpar_nz; ++iz){
        size_t ziref = eigfnmet->cpar_z_irefs ? eigfnmet->cpar_z_irefs[iz] : iz;
        if(model->isLiquid[ziref] || (ziref+1 == nlay && !bottom_halfspace)){
            continue;
        }

        cplx_t up = wave_above[ziref+1][0];
        cplx_t down = wave_below[ziref][1];
        if(up == 0.0 && down == 0.0){
            continue;
        }

        const MODEL1D_LAYER_STATE *lay = &mstat->layers[ziref];
        cplx_t mu = lay->mu;
        real_t rho = model->Rho[ziref];
        real_t dz = -1.0;
        if(ziref == 0 && model->topbound == GRT_BOUND_HALFSPACE){
            down = 0.0;
        } else {
            // 子层两端分别作为下行和上行位移的参考面
            const real_t *zs = eigfnmet->cpar_zs;
            real_t h = zs ? zs[iz] - model->Dep[ziref] : 0.0;
            down *= grt_get_layer_delay_SH(mstat, ziref, h);
            if(ziref+1 < nlay){
                real_t remaining = fmax(0.0, model->Thk[ziref] - h);
                dz = (zs && iz+1 < cpar_nz) ? fmin(remaining, zs[iz+1] - zs[iz]) : remaining;
                up *= grt_get_layer_delay_SH(mstat, ziref, remaining - dz);
            } else {
                up = 0.0;
            }
        }

        cplx_t sub_egyint[2];
        energy_integrals_single_layer_Love(lay->b, dz, up, down, sub_egyint);

        // I1
        eigfn->egyint[0] += 0.5 * rho * sub_egyint[0];

        // I2
        eigfn->egyint[1] += 0.5 * mu * sub_egyint[0];

        // 位移和位移偏导的交叉项为0
        eigfn->egyint[2] += 0.0;

        // I3
        eigfn->egyint[3] += 0.5 * mu * sub_egyint[1];

        // 计算相速度敏感核
        if(eigfn->csens!=NULL){
            phase_sensitivity_numerator_single_layer_Love(rho, creal(mstat->omega), eigenK, mu, sub_egyint, eigfn->csens[iz]);
            // 去掉系数
            eigfn->csens[iz][1] /= mstat->mod1d->Vb[ziref];
            eigfn->csens[iz][2] /= rho;
        }

    }
    
    // 修正敏感核系数
    if(eigfn->csens!=NULL){
        cplx_t dom = 4.0*GRT_SQUARE(eigenK)*eigfn->egyint[1];
        if(dom == 0.0){
            GRTRaiseError("Wrong execution.");
        }
        cplx_t factor = mstat->c_phase / dom;
        for(size_t iz = 0; iz < cpar_nz; ++iz){
            for(int j = 0; j < GRT_SNSTVTY_MAX; ++j){
                eigfn->csens[iz][j] *= factor;
            }
        }
    }

}



void grt_energy_integrals(
    const MODEL1D_STATE *mstat, const DISPER_TYPE wtype, const size_t ncols, 
    const cplx_t (*wave_below)[ncols], const cplx_t (*wave_above)[ncols],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn)
{
    if(wtype == GRT_DISPERSION_RAYL && ncols == GRT_RAYL_DIM){
        grt_energy_integrals_Rayl(mstat, wave_below, wave_above, eigfnmet, eigfn);
    }
    else if(wtype == GRT_DISPERSION_LOVE && ncols == GRT_LOVE_DIM) {
        grt_energy_integrals_Love(mstat, wave_below, wave_above, eigfnmet, eigfn);
    }
    else {
        GRTRaiseError("Wrong execution.");
    }
}
