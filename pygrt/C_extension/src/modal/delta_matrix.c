/**
 * @file   delta_matrix.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-11
 *
 * 全固体介质中 Rayleigh 波和 Love 波的 Fast Delta Matrix 久期函数
 * Love 波可在同一次递推中累计位移节点，为搜根提供零点计数
 */

#include "grt/modal/secular.h"
#include <string.h>

/**
 * 计算实数传播因子，双曲函数预先乘 exp(-q)，避免双曲函数溢出
 *
 * @param[in]      ratio        c / v
 * @param[in]      kh           波数乘层厚
 * @param[out]     C            缩放后的余弦或双曲余弦
 * @param[out]     S1           缩放后的带符号 r*sin 或 r*sinh
 * @param[out]     S2           缩放后的 sin/r 或 sinh/r
 * @return        指数缩放的非负指数 q，传播波取零
 */
static real_t delta_factors(real_t ratio, real_t kh, real_t *C, real_t *S1, real_t *S2)
{
    real_t r2 = (1.0 - ratio)*(1.0 + ratio);
    real_t r = sqrt(fabs(r2));
    real_t q = kh*r;
    real_t exponent = 0.0;
    real_t S;
    if(r2 > 0.0){
        exponent = q;
        // q >= 16 时 exp(-2q) 已小于 1.3e-14，直接使用双曲函数缩放后的渐近值
        if(q < 16.0){
            *C = 0.5*(1.0 + exp(-2.0*q));
            S = -0.5*expm1(-2.0*q);
        } else {
            *C = 0.5;
            S = 0.5;
        }
    } else {
        *C = cos(q);
        S = sin(q);
    }
    *S2 = r == 0.0 ? kh : S/r;
    *S1 = r2*(*S2);
    return exponent;
}

/**
 * 递推位移和应力分量，计算 Love 波的 Fast Delta Matrix 久期函数
 * 仅保留传播因子的指数缩放
 * 按需累计位移节点，根据 Sturm-Liouville 理论得到试探相速度以下的零点数
 *
 * @param[in]      mod1d        全固体模型
 * @param[in]      omega        角频率
 * @param[in]      cphase       相速度
 * @param[out]     count        给定相速度以下的零点数，不需要则传 NULL
 * @return        带符号的实数久期函数值
 */
static real_t fdm_love(const MODEL1D *mod1d, real_t omega, real_t cphase, size_t *count)
{
    real_t k = omega/cphase;
    size_t last = mod1d->n - 1;
    size_t nodes = 0;
    real_t u = mod1d->topbound == GRT_BOUND_RIGID ? 0.0 : 1.0;
    real_t t = mod1d->topbound == GRT_BOUND_RIGID ? 1.0 : 0.0;
    if(mod1d->topbound == GRT_BOUND_HALFSPACE){
        real_t ratio = cphase/mod1d->Vb[0];
        t = mod1d->Rho[0]*GRT_SQUARE(mod1d->Vb[0])*sqrt((1.0 - ratio)*(1.0 + ratio));
    }
    for(size_t i = mod1d->topbound == GRT_BOUND_HALFSPACE ? 1 : 0; i < last; ++i){
        real_t C, S1, S2;
        delta_factors(cphase/mod1d->Vb[i], k*mod1d->Thk[i], &C, &S1, &S2);
        real_t mu = mod1d->Rho[i]*GRT_SQUARE(mod1d->Vb[i]);
        real_t unew = C*u + S2*t/mu;
        real_t tnew = mu*S1*u + C*t;
        if(count != NULL){
            // 界面恰为节点时取位移向深处的极限符号，节点只计入上一个层段
            bool negative_u = signbit(u == 0.0 ? t : u);
            bool negative_unew = signbit(unew == 0.0 ? tnew : unew);
            bool changes = negative_u != negative_unew;
            if(cphase > mod1d->Vb[i]){
                real_t ratio = cphase/mod1d->Vb[i];
                real_t phase = k*mod1d->Thk[i]*sqrt((ratio - 1.0)*(ratio + 1.0));
                real_t periods = phase/PI;
                size_t halfcycles = (size_t)floor(periods);
                // 整半周期附近的除法舍入可能跨过边界，用传播中已有的正弦符号校正
                if((halfcycles%2 != 0) != (signbit(S2) != 0)){
                    if(periods - halfcycles < 0.5 && halfcycles > 0){
                        --halfcycles;
                    } else {
                        ++halfcycles;
                    }
                }
                nodes += halfcycles + (changes != (halfcycles%2 != 0));
            } else if(changes){
                ++nodes;
            }
        }
        u = unew;
        t = tnew;
    }
    if(mod1d->botbound == GRT_BOUND_RIGID){
        if(count != NULL){
            *count = nodes;
        }
        return u;
    }
    real_t mu = mod1d->Rho[last]*GRT_SQUARE(mod1d->Vb[last]);
    real_t s = mod1d->botbound == GRT_BOUND_HALFSPACE ?
        sqrt((1.0 - cphase/mod1d->Vb[last])*(1.0 + cphase/mod1d->Vb[last])) : 0.0;
    real_t secular = t + mu*s*u;
    if(count != NULL){
        // 自由底界面由应力符号修正计数，半空间由增长项符号修正计数
        bool negative_u = signbit(u == 0.0 ? t : u);
        if(negative_u != (signbit(secular) != 0)){
            ++nodes;
        }
        *count = nodes;
    }
    return secular/(1.0 + mu*s);
}

/** 复用同一次递推，返回 Love 波的 Fast Delta Matrix 久期函数值和可选的累计零点数 */
real_t grt_delta_love_secular(const MODEL1D *mod1d, real_t omega, real_t cphase, size_t *count)
{
    return fdm_love(mod1d, omega, cphase, count);
}

size_t grt_delta_love_count(const MODEL1D *mod1d, real_t omega, real_t cphase)
{
    size_t count = 0;
    fdm_love(mod1d, omega, cphase, &count);
    return count;
}

/**
 * 用 Fast Delta Matrix（Buchen and Ben-Hador, 1996）计算 Rayleigh 波久期函数，从顶界面向下递推五维向量
 * 使用 FDM 自身的幅值约定，仅保留传播因子的指数稳定缩放，不作逐层向量归一化
 *
 * @param[in]      mod1d        全固体模型
 * @param[in]      omega        实数角频率
 * @param[in]      cphase       相速度，低于半空间的 P、S 波速度
 * @return        带符号的实数久期函数
 */
static real_t fdm_rayleigh(const MODEL1D *mod1d, real_t omega, real_t cphase)
{
    size_t last = mod1d->n - 1;
    real_t k = omega/cphase;
    // 自由表面条件保留原算法中 mu0^2 幅值因子
    real_t t0 = 2.0 - GRT_SQUARE(cphase/mod1d->Vb[0]);
    real_t mu0 = mod1d->Rho[0]*GRT_SQUARE(mod1d->Vb[0]);
    real_t X[5] = {2.0*t0, -t0*t0, 0.0, 0.0, -4.0};
    for(size_t j = 0; j < 5; ++j){
        X[j] *= mu0*mu0;
    }
    // 令 a、b 为 P 势及其无量纲导数，c、d 为 SV 势及其无量纲导数
    // 用 ab 表示两组解的二阶子式，X 的分量依次为 ab、bd、bc、-ad、-ac，且 cd = -ab
    // 自由条件为 2b-tc = ta-2d = 0，刚性条件为 a-d = b-c = 0
    if(mod1d->topbound == GRT_BOUND_RIGID){
        X[0] = 1.0;  X[1] = -1.0;  X[2] = 0.0;  X[3] = 0.0;  X[4] = -1.0;
    } else if(mod1d->topbound == GRT_BOUND_HALFSPACE){
        real_t r = sqrt((1.0 - cphase/mod1d->Va[0])*(1.0 + cphase/mod1d->Va[0]));
        real_t s = sqrt((1.0 - cphase/mod1d->Vb[0])*(1.0 + cphase/mod1d->Vb[0]));
        X[0] = 0.0;  X[1] = r*s;  X[2] = r;  X[3] = -s;  X[4] = -1.0;
    }
    // 顶部半空间的厚度不参与传播，但仍需转换至下一层的势函数坐标
    for(size_t i = 0; i < last; ++i){
        real_t kh = mod1d->topbound == GRT_BOUND_HALFSPACE && i == 0 ? 0.0 : k*mod1d->Thk[i];
        real_t Ca, Cb, Sa1, Sa2, Sb1, Sb2;
        real_t qa = delta_factors(cphase/mod1d->Va[i], kh, &Ca, &Sa1, &Sa2);
        real_t qb = delta_factors(cphase/mod1d->Vb[i], kh, &Cb, &Sb1, &Sb2);
        real_t exponent = qa + qb;
        real_t a0 = exponent < 50.0 ? exp(-exponent) : 0.0;
        // 有限底界面位于末行顶面，末行物性不参与计算，终止前保持当前层坐标
        size_t next = i + 1 == last && mod1d->botbound != GRT_BOUND_HALFSPACE ? i : i + 1;
        real_t eps = mod1d->Rho[next]/mod1d->Rho[i];
        real_t eta = 2.0*(GRT_SQUARE(mod1d->Vb[i]/cphase) - eps*GRT_SQUARE(mod1d->Vb[next]/cphase));
        real_t a = eps + eta;
        real_t b = 1.0 - eta;
        // 先作 S、P 层内传播，再以密度比和速度参数转换到下一层
        real_t p1 = Cb*X[1] + Sb1*X[2];
        real_t p2 = Cb*X[3] + Sb1*X[4];
        real_t p3 = Sb2*X[1] + Cb*X[2];
        real_t p4 = Sb2*X[3] + Cb*X[4];
        real_t q1 = Ca*p1 - Sa1*p2;
        real_t q2 = Ca*p4 - Sa2*p3;
        real_t q3 = Ca*p3 - Sa1*p4;
        real_t q4 = Ca*p2 - Sa2*p1;
        // 不含传播函数的交叉项也必须乘同一个公共指数因子
        real_t x0 = X[0]*a0;
        // 按 Ivansson (1998) 利用 a'=a-1、b'=b-1 重排，七处双乘法各省去一次乘法
        real_t q1x = q1 + x0;
        real_t q2x = q2 + x0;
        real_t y1 = a*q1x - x0;
        real_t y2 = a*q2x - q2;
        real_t z1 = b*q1x - q1;
        real_t z2 = b*q2x - x0;
        real_t ysum = y1 + y2;
        X[0] = b*ysum - y1;
        X[1] = a*ysum - y2;
        X[2] = eps*q3;
        X[3] = eps*q4;
        X[4] = b*(z1 + z2) - z1;
    }
    // 对自由底界面的应力、刚性底界面的位移分别取二阶行列式
    if(mod1d->botbound == GRT_BOUND_FREE){
        real_t t = 2.0 - GRT_SQUARE(cphase/mod1d->Vb[last - 1]);
        return -4.0*t*X[0] - 4.0*X[1] - t*t*X[4];
    }
    if(mod1d->botbound == GRT_BOUND_RIGID){
        return 2.0*X[0] + X[1] + X[4];
    }
    // 半空间衰减条件给出最终久期函数，不再换算至 RDM 的幅值约定
    real_t r = sqrt((1.0 - cphase/mod1d->Va[last])*(1.0 + cphase/mod1d->Va[last]));
    real_t s = sqrt((1.0 - cphase/mod1d->Vb[last])*(1.0 + cphase/mod1d->Vb[last]));
    return X[1] + s*X[2] - r*(X[3] + s*X[4]);
}

real_t grt_delta_secular(const MODEL1D *mod1d, real_t omega, real_t cphase, DISPER_TYPE wtype)
{
    if(wtype == GRT_DISPERSION_LOVE){
        return fdm_love(mod1d, omega, cphase, NULL);
    }
    return fdm_rayleigh(mod1d, omega, cphase);
}

#if 0
// RDM 备份：保留约化复合矩阵实现供对照，正式计算使用上方的 FDM
/**
 * 从半空间向上递推 Dunkin 的五维复合向量，仅保留双曲函数的指数稳定缩放
 * 与 Fast Delta Matrix（Buchen and Ben-Hador, 1996）同属二阶子式递推
 * FDM 通过层内传播和界面转换的因子化减少运算，本实现采用显式五维复合矩阵
 *
 * @param[in]      mod1d        全固体模型
 * @param[in]      omega        实数角频率
 * @param[in]      cphase       相速度，低于半空间的 P、S 波速度
 * @return        带符号的 Dunkin 久期函数
 */
static real_t delta_rdm(const MODEL1D *mod1d, real_t omega, real_t cphase)
{
    real_t k = omega/cphase;
    real_t k2 = k*k;
    size_t last = mod1d->n - 1;
    real_t pa = cphase/mod1d->Va[last];
    real_t pb = cphase/mod1d->Vb[last];
    real_t ra = k*sqrt((1.0 - pa)*(1.0 + pa));
    real_t rb = k*sqrt((1.0 - pb)*(1.0 + pb));
    real_t rho = mod1d->Rho[last];
    real_t gammk = 2.0*GRT_SQUARE(mod1d->Vb[last]/omega);
    real_t gam = 2.0*GRT_SQUARE(mod1d->Vb[last]/cphase);
    real_t gamm1 = gam - 1.0;
    real_t e[5] = {
        rho*rho*(gamm1*gamm1 - gam*gammk*ra*rb),
        -rho*ra,
        rho*(gamm1 - gammk*ra*rb),
        rho*rb,
        k2 - ra*rb
    };
    for(size_t i = last; i-- > 0;){
        real_t Ca, Cb, Sa1, Sa2, Sb1, Sb2;
        real_t qa = delta_factors(cphase/mod1d->Va[i], k*mod1d->Thk[i], &Ca, &Sa1, &Sa2);
        real_t qb = delta_factors(cphase/mod1d->Vb[i], k*mod1d->Thk[i], &Cb, &Sb1, &Sb2);
        real_t w = Sa2/k;
        real_t x = k*Sa1;
        real_t y = Sb2/k;
        real_t z = k*Sb1;
        real_t exponent = qa + qb;
        real_t a0 = exponent < 50.0 ? exp(-exponent) : 0.0;
        real_t cpcq = Ca*Cb;
        real_t cpy = Ca*y;
        real_t cpz = Ca*z;
        real_t cqw = Cb*w;
        real_t cqx = Cb*x;
        real_t xy = x*y;
        real_t xz = x*z;
        real_t wy = w*y;
        real_t wz = w*z;
        rho = mod1d->Rho[i];
        gammk = 2.0*GRT_SQUARE(mod1d->Vb[i]/omega);
        gam = 2.0*GRT_SQUARE(mod1d->Vb[i]/cphase);
        gamm1 = gam - 1.0;
        real_t twgm1 = gam + gamm1;
        real_t gmgmk = gam*gammk;
        real_t gmgm1 = gam*gamm1;
        real_t gm1sq = gamm1*gamm1;
        real_t rho2 = rho*rho;
        real_t a0pq = a0 - cpcq;
        real_t t = -2.0*k2;
        real_t ca[5][5];

        // 各列与半空间复合向量相乘，指数因子同时作用于所有矩阵元素
        ca[0][0] = cpcq - 2.0*gmgm1*a0pq - gmgmk*xz - k2*gm1sq*wy;
        ca[0][1] = (k2*cpy - cqx)/rho;
        ca[0][2] = -(twgm1*a0pq + gammk*xz + k2*gamm1*wy)/rho;
        ca[0][3] = (cpz - k2*cqw)/rho;
        ca[0][4] = -(2.0*k2*a0pq + xz + k2*k2*wy)/rho2;
        ca[1][0] = (gmgmk*cpz - gm1sq*cqw)*rho;
        ca[1][1] = cpcq;
        ca[1][2] = gammk*cpz - gamm1*cqw;
        ca[1][3] = -wz;
        ca[1][4] = ca[0][3];
        ca[3][0] = (gm1sq*cpy - gmgmk*cqx)*rho;
        ca[3][1] = -xy;
        ca[3][2] = gamm1*cpy - gammk*cqx;
        ca[3][3] = cpcq;
        ca[3][4] = ca[0][1];
        ca[4][0] = -(2.0*gmgmk*gm1sq*a0pq + gmgmk*gmgmk*xz + gm1sq*gm1sq*wy)*rho2;
        ca[4][1] = ca[3][0];
        ca[4][2] = -(gammk*gamm1*twgm1*a0pq + gam*gammk*gammk*xz + gamm1*gm1sq*wy)*rho;
        ca[4][3] = ca[1][0];
        ca[4][4] = ca[0][0];
        ca[2][0] = t*ca[4][2];
        ca[2][1] = t*ca[3][2];
        ca[2][2] = a0 + 2.0*(cpcq - ca[0][0]);
        ca[2][3] = t*ca[1][2];
        ca[2][4] = t*ca[0][2];

        real_t next[5] = {0.0};
        for(size_t j = 0; j < 5; ++j){
            for(size_t m = 0; m < 5; ++m){
                next[j] += e[m]*ca[m][j];
            }
        }
        memcpy(e, next, sizeof(e));
    }
    return e[0];
}

#endif
