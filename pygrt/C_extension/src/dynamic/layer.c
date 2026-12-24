/**
 * @file   layer.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * P-SV 波和 SH 波的反射透射系数矩阵，参考：
 * 
 *         1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.  
 *         2. Yao Z. X. and D. G. Harkrider. 1983. A generalized refelection-transmission coefficient 
 *               matrix and discrete wavenumber method for synthetic seismograms. BSSA. 73(6). 1685-1699
 * 
 */

/*
 * 固体层中，将上、下行波分别由垂直波函数换基为单向位移，液体层仍用 P 波势
 * z 轴向下为正，传播方向 s 取上行 U 为 -1，下行 D 为 +1
 * 沿传播方向前进 h 时，深度由 z 变为 z+s*h，P 波和 S 波的指数因子分别为 exp(-a*h) 和 exp(-b*h)
 * 因此沿 z 求导时，两个指数因子分别乘以 -s*a 和 -s*b
 *
 * ======================== P-SV 波换基，公式(5.2.19-20) =======================
 *
 *   f_s = (P_s,SV_s)^T,    u_s = (q_s,w_s)^T = A_s f_s
 *   (q,w,sigma,tau)^T = D (P_U,SV_U,P_D,SV_D)^T = D_u (q_U,w_U,q_D,w_D)^T
 *
 *       [ D11  D12 ]   [ A_U  A_D ]          [    k  -s*b ]               [    Omg  -s*k*b ]
 *   D = [ D21  D22 ] = [ S_U  S_D ]    A_s = [ -s*a     k ]    S_s = 2*mu [ -s*k*a     Omg ]
 *
 *   ka2 = (omega/Vp)^2,    kb2 = (omega/Vs)^2,    xi2 = Vs^2/Vp^2
 *   a^2 = k^2 - ka2,       b^2 = k^2 - kb2,       Omg = k^2 - kb2/2
 *
 * 大慢度下 a 和 b 均接近 k，直接求 a-b 和 k^2-a*b 会发生相消
 * 将两式分别乘以 a+b，利用 a^2 和 b^2 的关系提出公共因子 kb2，得到
 *
 *   d = a-b = kb2*chi,           chi = (1-xi2)/(a+b)
 *   detA = k^2 - a*b = kb2*G,    G = (a+xi2*b)/(a+b) = xi2 + a*chi = 1 - b*chi
 *   H = 2*G-1 = xi2 + d*chi = (2*xi2-1) + 2*a*chi = 1 - 2*b*chi
 *
 * 将 f_s = A_s^(-1) u_s 代入位移和应力的表达式，约去分子与 detA 中的 kb2
 *
 *                                         [  1    0    1    0 ]
 *   D_u = D diag(A_U^(-1), A_D^(-1)) =    [  0    1    0    1 ]    za = mu*a/G
 *                                         [ zc   zb   zc  -zb ]    zb = mu*b/G
 *                                         [ za   zc  -za   zc ]    zc = mu*k*H/G
 *
 *   反射或透射矩阵    f_out = M f_in,    u_out = M_u u_in,    M_u = A_out M A_in^(-1)
 *
 * 单向阻抗矩阵 Z_s，牵引分量按位移方向排列
 *
 *                                         [ -s*za     zc ]
 *   (tau_s,sigma_s)^T = Z_s u_s,    Z_s = [    zc  -s*zb ]
 *
 * 位移深度导数矩阵 L_s
 *
 *                                                               [    -s*a  -k*b*chi ]
 *   du_s/dz = L_s u_s,    L_s = -s A_s diag(a,b) A_s^(-1) = 1/G [ k*a*chi  -s*b*xi2 ]
 *
 * 层内时延矩阵 E_s(h)
 *
 *   u_s(z + s*h) = E_s(h) u_s(z),    E_s(h) = A_s diag(exp(-a*h), exp(-b*h)) A_s^(-1)
 *
 *   ea = exp(-a*h),    eb = exp(-b*h),    g(h) = (eb - ea)/d，d = 0 时 g(h) = h*eb
 *
 * 指数差 eb - ea = d*g(h) 与 detA 约去公共因子 kb2，得 C = (eb - ea)/detA = g(h)*chi/G
 *
 *            [ eb - k^2*C     -s*k*b*C ]   [ ea - a*b*C     -s*k*b*C ]
 *   E_s(h) = [    s*k*a*C   eb + a*b*C ] = [    s*k*a*C   ea + k^2*C ]
 *
 * 令 x = d*h，phi(x) = (1 - exp(-x))/x，phi(0) = 1
 * 将 g(h) 分解为 t*w，波数与 t 相乘后无量纲，例如 k*b*C = (k*chi/G)*(b*t)*w
 *
 *   t = h,      w = eb*phi(x)
 *   t = 1/d,    w = eb - ea      (d != 0)
 *
 * 提出指数差商得 E_s(h) = eb I + g(h) B_s，其中
 *
 *                             [  -k^2  -s*k*b ]
 *   B_s = b I + s L_s = chi/G [ s*k*a     a*b ]
 *
 * ======================= SH 波换基，公式(5.2.21-22) ===========================
 *
 *   v_s = k*SH_s,    (v,tau_L)^T = T (SH_U,SH_D)^T = T_u (v_U,v_D)^T
 *
 *                          [   1      1  ]
 *   T = k T_u,       T_u = [ mu*b  -mu*b ]
 *
 *   单向阻抗          tau_{L,s} = Z_s v_s,             Z_s = -s*mu*b
 *   位移深度导数      dv_s/dz = L_s v_s,                L_s = -s*b
 *   层内时延          v_s(z + s*h) = E_s(h) v_s(z),    E_s(h) = exp(-b*h)
 */

#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <string.h>

#include "grt/dynamic/layer.h"
#include "grt/common/model.h"
#include "grt/common/matrix.h"
#include "grt/common/util.h"

#include "grt/common/checkerror.h"

/* 定义用于提取相邻两层物性参数的宏 */
#define MODEL_2LAYS_ATTRIB(MM, T, N) \
    T N##1 = MM->N[iy-1];\
    T N##2 = MM->N[iy];\


void grt_get_layer_impedance_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, cplx_t Z[2][2])
{
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    Z[0][0] = -s*lay->za;    Z[0][1] = lay->zc;
    Z[1][0] = lay->zc;       Z[1][1] = -s*lay->zb;
}

cplx_t grt_get_layer_impedance_SH(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s)
{
    return mstat->layers[iy].mu*grt_get_layer_depth_derivative_SH(mstat, iy, s);
}

void grt_get_layer_depth_derivative_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, cplx_t L[2][2])
{
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    cplx_t invG = 1.0/lay->G;
    cplx_t kchi = mstat->k*lay->chi;
    L[0][0] = -s*lay->a*invG;     L[0][1] = -kchi*lay->b*invG;
    L[1][0] = kchi*lay->a*invG;   L[1][1] = -s*lay->b*lay->xi2*invG;
}

cplx_t grt_get_layer_depth_derivative_SH(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s)
{
    return -s*mstat->layers[iy].b;
}

/** 构造 P-SV 时延矩阵，同时返回 SH 共用的时延因子 */
static cplx_t layer_delay(const MODEL1D_STATE *mstat, size_t iy, real_t h, cplx_t U[2][2], cplx_t D[2][2])
{
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    cplx_t eb = 0.0;
    cplx_t E[2][2] = {0};
    if(mstat->mod1d->isLiquid[iy]){
        E[0][0] = exp(-lay->a*h);
    } else if(h == 0.0){
        eb = 1.0;
        E[0][0] = E[1][1] = eb;
    } else if(mstat->k == 0.0){
        // 正入射时两个方向分量解耦，避免用两个指数的差恢复 P 波
        eb = exp(-lay->b*h);
        E[0][0] = eb;
        E[1][1] = exp(-lay->a*h);
    } else {
        cplx_t k = mstat->k, a = lay->a, b = lay->b;
        cplx_t dh = lay->d*h;
        eb = exp(-b*h);

        // g = t*w，先将 t 与波数相乘，避免单独计算指数差商时下溢
        cplx_t ea, t, w;
        if(fabs(creal(dh)) <= 0.5 && fabs(cimag(dh)) <= 0.5){
            // dh 接近零时用 expm1 保留指数差，dh = 0 时取 phi(0) = 1
            cplx_t y = -grt_cexpm1(-dh);
            ea = (a == 0.0) ? 1.0 : eb - eb*y;
            t = h;
            w = eb*((dh == 0.0) ? 1.0 : y/dh);
        } else {
            // 直接计算两个传播因子，避免厚层中出现增长的指数
            ea = exp(-a*h);
            t = 1.0/lay->d;
            w = eb - ea;
        }

        cplx_t factor = lay->chi/lay->G;
        cplx_t kfactor = k*factor;
        cplx_t bg = (b*t)*w;
        E[0][1] =  kfactor*bg;
        E[1][0] = -kfactor*((a*t)*w);

        // eb - ea = (k^2 - a*b) C，用复数的 1 范数选较小的修正项，
        // 正入射附近用 k^2 C，临界点附近用 a*b C
        cplx_t k2 = k*k;
        cplx_t ab = a*b;
        if(fabs(creal(k2)) + fabs(cimag(k2)) <= fabs(creal(ab)) + fabs(cimag(ab))){
            cplx_t m = kfactor*((k*t)*w);
            E[0][0] = eb - m;
            E[1][1] = ea + m;
        } else {
            cplx_t m = (a*factor)*bg;
            E[0][0] = ea - m;
            E[1][1] = eb + m;
        }
    }
    if(U){
        grt_cmat2x2_assign(E, U);
    }
    if(D){
        D[0][0] =  E[0][0];    D[0][1] = -E[0][1];
        D[1][0] = -E[1][0];    D[1][1] =  E[1][1];
    }
    return eb;
}

void grt_get_layer_delay_PSV(const MODEL1D_STATE *mstat, size_t iy, real_t h, cplx_t U[2][2], cplx_t D[2][2])
{
    layer_delay(mstat, iy, h, U, D);
}

cplx_t grt_get_layer_delay_SH(const MODEL1D_STATE *mstat, size_t iy, real_t h)
{
    return mstat->mod1d->isLiquid[iy] ? 0.0 : exp(-mstat->layers[iy].b*h);
}

void grt_get_layer_delay_coef_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, cplx_t B[2][2])
{
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    cplx_t k = mstat->k;
    cplx_t factor = lay->chi/lay->G;
    B[0][0] = -k*k*factor;          B[0][1] = -s*k*lay->b*factor;
    B[1][0] = s*k*lay->a*factor;    B[1][1] = lay->a*lay->b*factor;
}

void grt_get_layer_incident_PSV(const MODEL1D_STATE *mstat, size_t iy, cplx_t M[2][2])
{
    if(mstat->mod1d->isLiquid[iy]){
        // 液体仅支持 P 波，振幅已经是波势
        M[0][0] = 1.0;    M[0][1] = 0.0;
        M[1][0] = 0.0;    M[1][1] = 0.0;
    } else {
        M[0][0] = mstat->k;               M[0][1] = mstat->layers[iy].b;
        M[1][0] = mstat->layers[iy].a;    M[1][1] = mstat->k;
    }
}

void grt_get_layer_receiver_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, bool deriv, cplx_t M[2][2])
{
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    if(mstat->mod1d->isLiquid[iy]){
        M[0][0] = deriv ? -s*lay->a*mstat->k : mstat->k;
        M[1][0] = deriv ? lay->a*lay->a : -s*lay->a;
        M[0][1] = M[1][1] = 0.0;
    } else if(deriv){
        grt_get_layer_depth_derivative_PSV(mstat, iy, s, M);
    } else {
        M[0][0] = M[1][1] = 1.0;
        M[0][1] = M[1][0] = 0.0;
    }
}

cplx_t grt_get_layer_receiver_SH(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, bool deriv)
{
    if(mstat->mod1d->isLiquid[iy]){
        return 0.0;
    }
    return deriv ? grt_get_layer_depth_derivative_SH(mstat, iy, s) : 1.0;
}

void grt_get_layer_field_PSV(const MODEL1D_STATE *mstat, size_t iy, const cplx_t up[2], const cplx_t down[2], cplx_t state[4], cplx_t dz[2])
{
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    cplx_t sum = up[0] + down[0];
    cplx_t diff = up[0] - down[0];
    if(mstat->mod1d->isLiquid[iy]){
        state[0] = mstat->k*sum;
        state[1] = lay->a*diff;
        state[2] = lay->pressure*sum;
        state[3] = 0.0;
        if(dz){
            dz[0] = mstat->k*state[1];
            dz[1] = lay->a*lay->a*sum;
        }
        return;
    }

    // 本征函数的应力顺序与阻抗矩阵相反
    state[0] = sum;
    state[1] = up[1] + down[1];
    state[2] = lay->zc*sum + lay->zb*(up[1] - down[1]);
    state[3] = lay->za*diff + lay->zc*state[1];
    if(dz){
        cplx_t L[2][2];
        grt_get_layer_depth_derivative_PSV(mstat, iy, WAVE_UP, L);
        dz[0] = L[0][0]*diff + L[0][1]*state[1];
        dz[1] = L[1][0]*sum + L[1][1]*(up[1] - down[1]);
    }
}

void grt_get_layer_field_SH(const MODEL1D_STATE *mstat, size_t iy, cplx_t up, cplx_t down, cplx_t state[2], cplx_t *dz)
{
    cplx_t deriv = grt_get_layer_depth_derivative_SH(mstat, iy, WAVE_UP)*(up - down);
    state[0] = up + down;
    state[1] = mstat->layers[iy].mu*deriv;
    if(dz){
        *dz = deriv;
    }
}


/** 自由面由零牵引确定反射，刚性面由零位移确定反射 */
void grt_get_layer_reflection_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR incident, GRT_BOUND_TYPE bound, cplx_t R[2][2])
{
    if(bound != GRT_BOUND_FREE && bound != GRT_BOUND_RIGID){
        GRTRaiseError("Expected a free or rigid boundary.");
    }

    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    memset(R, 0, 4*sizeof(cplx_t));
    if(mstat->mod1d->isLiquid[iy]){
        R[0][0] = (bound == GRT_BOUND_RIGID) ? 1.0 : -1.0;
    } else if(bound == GRT_BOUND_RIGID){
        R[0][0] = R[1][1] = -1.0;
    } else if(lay->a == 0.0 && lay->zc == 0.0){
        // lambda=0 时 zc/za = k/(a+b)，P 临界时取 k/b
        R[0][0] = R[1][1] = 1.0;
        R[0][1] = -2.0*incident*mstat->k/lay->b;
    } else {
        cplx_t prod = lay->za*lay->zb;
        cplx_t cross = lay->zc*lay->zc;
        cplx_t inv = 1.0/(prod - cross);
        R[0][0] = R[1][1] = (prod + cross)*inv;
        R[0][1] = -2.0*incident*lay->zb*lay->zc*inv;
        R[1][0] = -2.0*incident*lay->za*lay->zc*inv;
    }
}

cplx_t grt_get_layer_reflection_SH(const MODEL1D_STATE *mstat, size_t iy, GRT_BOUND_TYPE bound)
{
    if(bound != GRT_BOUND_FREE && bound != GRT_BOUND_RIGID){
        GRTRaiseError("Expected a free or rigid boundary.");
    }

    if(mstat->mod1d->isLiquid[iy]){
        return 0.0;
    }
    return (bound == GRT_BOUND_RIGID) ? -1.0 : 1.0;
}

void grt_topbound_RU_PSV(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    if(mod1d->topbound == GRT_BOUND_HALFSPACE){
        memset(mstat->M_top.RU, 0, sizeof(mstat->M_top.RU));
    } else {
        grt_get_layer_reflection_PSV(mstat, 0, WAVE_UP, mod1d->topbound, mstat->M_top.RU);
    }
}

void grt_topbound_RU_SH(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    if(mod1d->topbound == GRT_BOUND_HALFSPACE){
        mstat->M_top.RUL = 0.0;
    } else {
        mstat->M_top.RUL = grt_get_layer_reflection_SH(mstat, 0, mod1d->topbound);
    }
}

void grt_botbound_RD_PSV(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    size_t nlay = mod1d->n;
    if(mod1d->botbound == GRT_BOUND_HALFSPACE){
        grt_RT_matrix_PSV(mstat, nlay-1, &mstat->M_bot);
    } else {
        grt_get_layer_reflection_PSV(mstat, nlay-2, WAVE_DOWN, mod1d->botbound, mstat->M_bot.RD);
    }
    cplx_t U[2][2], D[2][2];
    grt_get_layer_delay_PSV(mstat, nlay-2, mod1d->Thk[nlay-2], U, D);
    grt_cmat2x2_mul(U, mstat->M_bot.RD, mstat->M_bot.RD);
    grt_cmat2x2_mul(mstat->M_bot.RD, D, mstat->M_bot.RD);
}

void grt_botbound_RD_SH(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    size_t nlay = mod1d->n;
    if(mod1d->botbound == GRT_BOUND_HALFSPACE){
        grt_RT_matrix_SH(mstat, nlay-1, &mstat->M_bot);
    } else {
        mstat->M_bot.RDL = grt_get_layer_reflection_SH(mstat, nlay-2, mod1d->botbound);
    }
    cplx_t exb = grt_get_layer_delay_SH(mstat, nlay-2, mod1d->Thk[nlay-2]);
    mstat->M_bot.RDL *= exb*exb;
}


/** 接收点处叠加入射波与反射波，M = M_s + M_(-s) R */
static void receiver_PSV(const MODEL1D_STATE *mstat, bool deriv, cplx_t M[2][2])
{
    size_t iy = mstat->mod1d->ircv;
    bool up = mstat->mod1d->ircvup;
    cplx_t direct[2][2], reflected[2][2];
    grt_get_layer_receiver_PSV(mstat, iy, up ? WAVE_UP : WAVE_DOWN, deriv, direct);
    grt_get_layer_receiver_PSV(mstat, iy, up ? WAVE_DOWN : WAVE_UP, deriv, reflected);
    grt_cmat2x2_mul(reflected, up ? mstat->M_FA.RU : mstat->M_BL.RD, M);
    grt_cmat2x2_add(direct, M, M);
}

/** SH 波位移同号叠加，深度导数反号叠加，先提出公共因子再计算 1 - R */
static cplx_t receiver_SH(const MODEL1D_STATE *mstat, bool deriv)
{
    size_t iy = mstat->mod1d->ircv;
    bool up = mstat->mod1d->ircvup;
    cplx_t direct = grt_get_layer_receiver_SH(mstat, iy, up ? WAVE_UP : WAVE_DOWN, deriv);
    if(direct == 0.0){
        return 0.0;
    }
    cplx_t R = up ? mstat->M_FA.RUL : mstat->M_BL.RDL;
    return direct*(deriv ? 1.0 - R : 1.0 + R);
}

void grt_wave2qwv_REV_PSV(MODEL1D_STATE *mstat)
{
    receiver_PSV(mstat, false, mstat->R_EV);
}

void grt_wave2qwv_REV_SH(MODEL1D_STATE *mstat)
{
    mstat->R_EVL = receiver_SH(mstat, false);
}

void grt_wave2qwv_z_REV_PSV(MODEL1D_STATE *mstat)
{
    receiver_PSV(mstat, true, mstat->uiz_R_EV);
}

void grt_wave2qwv_z_REV_SH(MODEL1D_STATE *mstat)
{
    mstat->uiz_R_EVL = receiver_SH(mstat, true);
}


void grt_RT_matrix_ll_PSV(const MODEL1D_STATE *mstat, size_t iy, RT_MATRIX *M)
{
    cplx_t a1 = mstat->layers[iy-1].a;
    cplx_t a2 = mstat->layers[iy].a;
    MODEL_2LAYS_ATTRIB(mstat->mod1d, real_t, Rho);

    if(a1 == a2){
        a1 = a2 = 1.0;
    }
    cplx_t A = a1*Rho2 + a2*Rho1;

    M->RD[0][0] = (a1*Rho2 - a2*Rho1)/A;
    M->RD[0][1] = M->RD[1][0] = M->RD[1][1] = 0.0;
    
    M->RU[0][0] = (a2*Rho1 - a1*Rho2)/A;
    M->RU[0][1] = M->RU[1][0] = M->RU[1][1] = 0.0;

    M->TD[0][0] = 2.0*a1*Rho1/A;
    M->TD[0][1] = M->TD[1][0] = M->TD[1][1] = 0.0;

    M->TU[0][0] = 2.0*a2*Rho2/A;
    M->TU[0][1] = M->TU[1][0] = M->TU[1][1] = 0.0;

}

void grt_RT_matrix_ll_SH(RT_MATRIX *M)
{
    M->RDL = 0.0;
    M->RUL = 0.0;
    M->TDL = 0.0;
    M->TUL = 0.0;
}



void grt_Q_mat3x3_ls_PSV(const MODEL1D_STATE *mstat, size_t iy, cplx_t Qin[3][3], cplx_t Qout[3][3])
{
    bool above = mstat->mod1d->isLiquid[iy-1];
    const MODEL1D_LAYER_STATE *fluid = &mstat->layers[above ? iy-1 : iy];
    const MODEL1D_LAYER_STATE *solid = &mstat->layers[above ? iy : iy-1];
    WAVE_DIR s = above ? WAVE_DOWN : WAVE_UP;

    // s 为液体侧入射方向，固体侧入射方向为 -s
    // 列依次为液体 P、固体 q、w，行依次匹配 w、sigma 和固体零剪应力
    Qin[0][0] = s*fluid->a;          Qin[0][1] = 0.0;           Qin[0][2] = 1.0;
    Qin[1][0] = -fluid->pressure;    Qin[1][1] = solid->zc;      Qin[1][2] = s*solid->zb;
    Qin[2][0] = 0.0;                Qin[2][1] = -s*solid->za;   Qin[2][2] = -solid->zc;

    Qout[0][0] = s*fluid->a;         Qout[0][1] = 0.0;          Qout[0][2] = -1.0;
    Qout[1][0] = fluid->pressure;    Qout[1][1] = -solid->zc;    Qout[1][2] = s*solid->zb;
    Qout[2][0] = 0.0;               Qout[2][1] = -s*solid->za;  Qout[2][2] = solid->zc;
}

void grt_RT_mat3x3_ls_PSV(const MODEL1D_STATE *mstat, size_t iy, cplx_t RT[3][3])
{
    cplx_t rhs[3][3], Q[3][3];
    grt_Q_mat3x3_ls_PSV(mstat, iy, rhs, Q);
    // 利用第一行消去固体 w，保留液体临界点 a=0
    cplx_t A[2][2] = {
        {Q[1][0] + Q[1][2]*Q[0][0], Q[1][1]},
        {Q[2][2]*Q[0][0],           Q[2][1]}
    };
    // 消元后第二行的右端为 (A10,A11,0)，两边可同时约去公共的 P 垂向波数
    if(A[1][0] == 0.0 && A[1][1] == 0.0){
        bool above = mstat->mod1d->isLiquid[iy-1];
        size_t is = above ? iy : iy-1;
        WAVE_DIR s = above ? WAVE_DOWN : WAVE_UP;
        const MODEL1D_LAYER_STATE *solid = &mstat->layers[is];
        cplx_t m = solid->mu/solid->G;
        // 液固共同 P 临界时约去 a，否则固体满足 lambda=0，取 zc/a 的极限 m*k/b
        A[1][0] = (Q[0][0] == 0.0) ? s*solid->zc : Q[0][0]*m*mstat->k/solid->b;
        A[1][1] = -s*m;
    }
    // 将消元方程的前两列减去 A，右端只剩 2*Qin 的正应力行
    // 直接求反射势相对单位入射的增量，避免大慢度下用两个接近的势相减求透射位移
    grt_cmat2x2_inv(A, A);
    for(size_t j = 0; j < 3; ++j){
        cplx_t load = 2.0*rhs[1][j];
        RT[0][j] = A[0][0]*load;
        RT[1][j] = A[1][0]*load;
        RT[2][j] = Q[0][0]*RT[0][j];
    }
    RT[0][0] += 1.0;
    RT[1][1] += 1.0;
    RT[2][2] -= 1.0;
}

void grt_RT_matrix_ls_PSV(const MODEL1D_STATE *mstat, size_t iy, RT_MATRIX *M)
{
    bool above = mstat->mod1d->isLiquid[iy-1];
    cplx_t (*fluid)[2] = above ? M->RD : M->RU;
    cplx_t (*solid)[2] = above ? M->RU : M->RD;
    cplx_t (*into_solid)[2] = above ? M->TD : M->TU;
    cplx_t (*into_fluid)[2] = above ? M->TU : M->TD;
    cplx_t RT[3][3];
    grt_RT_mat3x3_ls_PSV(mstat, iy, RT);
    fluid[0][0] = RT[0][0];
    fluid[1][1] = fluid[0][1] = fluid[1][0] = 0.0;
    for(size_t i = 0; i < 2; ++i){
        into_solid[i][0] = RT[i+1][0];
        into_fluid[0][i] = RT[0][i+1];
        into_solid[i][1] = into_fluid[1][i] = 0.0;
        for(size_t j = 0; j < 2; ++j){
            solid[i][j] = RT[i+1][j+1];
        }
    }
}

void grt_RT_matrix_ls_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    if(mstat->mod1d->isLiquid[iy-1] && mstat->mod1d->isLiquid[iy]){
        GRTRaiseError("fluid-fluid interface is not allowed.\n");
    }

    // 固体侧相当于自由面，液体侧无 SH 波
    M->RDL = grt_get_layer_reflection_SH(mstat, iy-1, GRT_BOUND_FREE);
    M->RUL = grt_get_layer_reflection_SH(mstat, iy,   GRT_BOUND_FREE);
    M->TDL = M->TUL = 0.0;
}

void grt_RT_matrix_ss_PSV(const MODEL1D_STATE *mstat, size_t iy, RT_MATRIX *M)
{
    const MODEL1D_LAYER_STATE *lay1 = &mstat->layers[iy-1];
    const MODEL1D_LAYER_STATE *lay2 = &mstat->layers[iy];
    cplx_t za1 = lay1->za;
    cplx_t za2 = lay2->za;
    cplx_t zb1 = lay1->zb;
    cplx_t zb2 = lay2->zb;

    // 两侧总位移相等，(Z1U-Z2D) T = 2 diag(za,zb)
    cplx_t c01 = lay1->zc - lay2->zc;
    cplx_t c10 = c01;

    // 共同 P 临界附近，zc = k*(-lambda + za*chi/xi2)
    // 两侧 lambda 相同时，第一行及其右端同时约去 a，临界点直接沿用该式
    if(lay1->a == lay2->a && lay1->lambda == lay2->lambda && cabs(lay1->a) <= 0.5*cabs(lay1->b)){
        za1 = lay1->mu/lay1->G;
        za2 = lay2->mu/lay2->G;
        c01 = mstat->k*(za1*lay1->chi/lay1->xi2 - za2*lay2->chi/lay2->xi2);
        c10 = lay1->a*c01;
    }

    // 共同 S 临界附近，zc = k*(mu - zb*chi)，两侧 mu 相同时第二行及其右端同时约去 b
    if(lay1->b == lay2->b && lay1->mu == lay2->mu && cabs(lay1->b) <= 0.5*cabs(lay1->a)){
        zb1 = lay1->mu/lay1->G;
        zb2 = lay2->mu/lay2->G;
        c10 = mstat->k*(zb2*lay2->chi - zb1*lay1->chi);
        c01 = lay1->b*c10;
    }

    cplx_t a = za1 + za2;
    cplx_t b = zb1 + zb2;
    cplx_t cross = c01*c10;
    cplx_t inv = 1.0/(a*b - cross);
    M->TD[0][0] =  2.0*b*za1*inv;    M->TD[0][1] = -2.0*c01*zb1*inv;
    M->TD[1][0] = -2.0*c10*za1*inv;    M->TD[1][1] =  2.0*a*zb1*inv;
    M->TU[0][0] =  2.0*b*za2*inv;    M->TU[0][1] = -2.0*c01*zb2*inv;
    M->TU[1][0] = -2.0*c10*za2*inv;    M->TU[1][1] =  2.0*a*zb2*inv;

    // 对角反射直接用阻抗差，弱反射时避免从透射中减去 1
    M->RD[0][0] = ((za1-za2)*b + cross)*inv;    M->RD[0][1] = M->TD[0][1];
    M->RD[1][1] = ((zb1-zb2)*a + cross)*inv;    M->RD[1][0] = M->TD[1][0];
    M->RU[0][0] = ((za2-za1)*b + cross)*inv;    M->RU[0][1] = M->TU[0][1];
    M->RU[1][1] = ((zb2-zb1)*a + cross)*inv;    M->RU[1][0] = M->TU[1][0];
}

void grt_RT_matrix_ss_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    // 同一垂向波数先约去公共因子，保留共同临界点的极限
    cplx_t z1 = mstat->layers[iy-1].mu;
    cplx_t z2 = mstat->layers[iy].mu;
    if(mstat->layers[iy-1].b != mstat->layers[iy].b){
        z1 = grt_get_layer_impedance_SH(mstat, iy-1, WAVE_UP);
        z2 = grt_get_layer_impedance_SH(mstat, iy,   WAVE_UP);
    }

    cplx_t inv = 1.0 / (z1 + z2);
    M->RUL = (z2 - z1) * inv;
    M->RDL = -M->RUL;
    M->TDL = 2.0*z1 * inv;
    M->TUL = 2.0*z2 * inv;
}



void grt_RT_matrix_PSV(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL_2LAYS_ATTRIB(mstat->mod1d, bool, isLiquid);
    
    // 根据界面两侧的具体情况选择函数
    if(!isLiquid1 && !isLiquid2){
        grt_RT_matrix_ss_PSV(mstat, iy, M);
    }
    else if(isLiquid1 && isLiquid2){
        grt_RT_matrix_ll_PSV(mstat, iy, M);
    }
    else{
        grt_RT_matrix_ls_PSV(mstat, iy, M);
    }
}


void grt_RT_matrix_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL_2LAYS_ATTRIB(mstat->mod1d, bool, isLiquid);
    
    // 根据界面两侧的具体情况选择函数
    if(!isLiquid1 && !isLiquid2){
        grt_RT_matrix_ss_SH(mstat, iy, M);
    }
    else if(isLiquid1 && isLiquid2){
        grt_RT_matrix_ll_SH(M);
    }
    else{
        grt_RT_matrix_ls_SH(mstat, iy, M);
    }
}


/** 固固界面有 TD = I + RD，逐行共用 RD*D 和 TD*D 的乘积 */
static void delay_down_ss_PSV(RT_MATRIX *M, const cplx_t D[2][2])
{
    // |1+r|^2 - |r|^2 = 1 + 2 Re(r)，直接计算对角元模较小的一行，避免相消
    for(int i = 0; i < 2; ++i){
        bool use_TD = creal(M->RD[i][i]) < -0.5;
        const cplx_t *row = use_TD ? M->TD[i] : M->RD[i];
        cplx_t x = row[0]*D[0][0] + row[1]*D[1][0];
        cplx_t y = row[0]*D[0][1] + row[1]*D[1][1];
        if(use_TD){
            M->TD[i][0] = x;              M->TD[i][1] = y;
            M->RD[i][0] = x - D[i][0];    M->RD[i][1] = y - D[i][1];
        } else {
            M->RD[i][0] = x;              M->RD[i][1] = y;
            M->TD[i][0] = x + D[i][0];    M->TD[i][1] = y + D[i][1];
        }
    }
}

/** 物理界面在上端附加一层，返回本层的 SH 时延因子 */
static cplx_t delay_RT_PSV(const MODEL1D_STATE *mstat, size_t iy, RT_MATRIX *M)
{
    cplx_t U[2][2], D[2][2];
    const MODEL1D *mod1d = mstat->mod1d;
    if(mod1d->Thk[iy-1] == 0.0 && !mod1d->isLiquid[iy-1]){
        return 1.0;
    }
    cplx_t eb = layer_delay(mstat, iy-1, mod1d->Thk[iy-1], U, D);
    // 高精度模式保留原有的长双精度矩阵乘法
    if(!GRT_USE_HIGH_PRECISION && !mod1d->isLiquid[iy-1] && !mod1d->isLiquid[iy]){
        delay_down_ss_PSV(M, D);
        grt_cmat2x2_mul(U, M->RD, M->RD);
    } else {
        grt_cmat2x2_mul(U, M->RD, M->RD);
        grt_cmat2x2_mul(M->RD, D, M->RD);
        grt_cmat2x2_mul(M->TD, D, M->TD);
    }
    grt_cmat2x2_mul(U, M->TU, M->TU);
    return eb;
}

/** 将 SH 时延因子附加到物理界面 */
static void delay_RT_SH(RT_MATRIX *M, cplx_t eb)
{
    M->RDL *= eb*eb;
    M->TDL *= eb;
    M->TUL *= eb;
}

void grt_delay_RT_matrix(const MODEL1D_STATE *mstat, size_t iy, RT_MATRIX *M)
{
    cplx_t eb = delay_RT_PSV(mstat, iy, M);
    delay_RT_SH(M, eb);
}

void grt_delay_RT_matrix_PSV(const MODEL1D_STATE *mstat, size_t iy, RT_MATRIX *M)
{
    delay_RT_PSV(mstat, iy, M);
}

void grt_delay_RT_matrix_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    cplx_t eb = grt_get_layer_delay_SH(mstat, iy-1, mstat->mod1d->Thk[iy-1]);
    delay_RT_SH(M, eb);
}

void grt_delay_GRT_matrix(const MODEL1D_STATE *mstat, size_t iy, RT_MATRIX *M)
{
    // 虚拟界面在广义层的下端附加传播
    real_t h = mstat->mod1d->Thk[iy-1];
    cplx_t U[2][2], D[2][2];
    cplx_t exb = layer_delay(mstat, iy-1, h, U, D);
    grt_cmat2x2_mul(D, M->RU, M->RU);
    grt_cmat2x2_mul(M->RU, U, M->RU);
    grt_cmat2x2_mul(D, M->TD, M->TD);
    grt_cmat2x2_mul(M->TU, U, M->TU);

    M->RUL *= exb*exb;
    M->TDL *= exb;
    M->TUL *= exb;
}
