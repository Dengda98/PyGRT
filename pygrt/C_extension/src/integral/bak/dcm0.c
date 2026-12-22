/**
 * @file   dcm0.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 *
 *     DCM 的校正系数
 *
 */

#include "grt/common/bessel.h"
#include "grt/common/const.h"
#include "grt/integral/bak/dcm0.h"
#include "grt/integral/k_integ.h"

void grt_dcm_subtract(const GRT_CONVERG_DCM_COEF *dcm, real_t k, cplxChnlGrid QWV, bool calc_upar, cplxChnlGrid QWVz)
{
    real_t zscale = k / dcm->kmax;
    GRT_LOOP_ChnlGrid(im, c){
        QWV[im][c] -= dcm->QWV_cut[im][c];
        if(calc_upar){
            QWVz[im][c] -= zscale * dcm->QWVz_cut[im][c];
        }
    }
}

/** 各阶 Bessel 函数的校正系数，数组下标为 m */
typedef struct {
    real_t u[GRT_MORDER_MAX+1];        ///< 位移普通项
    real_t u_near[GRT_MORDER_MAX+1];   ///< 位移近场项
    real_t uz[GRT_MORDER_MAX+1];       ///< 深度导数普通项
    real_t uz_near[GRT_MORDER_MAX+1];  ///< 深度导数近场项
    real_t ur[GRT_MORDER_MAX+1];       ///< 径向导数普通项
    real_t ur_near[GRT_MORDER_MAX+1];  ///< 径向导数近场项
} DCM_COEF;

/**
 * 用与数值积分相同的分量组合补回解析积分，除以外部统一乘入的 dk
 *
 * @param[in]      force   单力源校正系数
 * @param[in]      couple  力偶源校正系数
 * @param[in]      dk      波数步长
 * @param[in]      zscale  深度导数核的额外比例因子
 * @param[in]      QWV     位移核系数
 * @param[in]      QWVz    深度导数核系数
 * @param[in]      ir      震中距下标
 * @param[in,out]  K       积分结果
 */
static void add_moments(
    const DCM_COEF *force, const DCM_COEF *couple, real_t dk, real_t zscale,
    const cplxChnlGrid QWV, const cplxChnlGrid QWVz, size_t ir, K_INTEG *K)
{
    for(int im = 0; im < GRT_SRC_M_NUM; ++im){
        int m = GRT_SRC_M_ORDERS[im];
        const DCM_COEF *coef = GRT_SRC_M_INDEX_IS_FORCE(im) ? force : couple;
        cplx_t u[GRT_INTEG_NUM], uz[GRT_INTEG_NUM], ur[GRT_INTEG_NUM];
        grt_int_Pk_row(m, coef->u, coef->u_near, QWV[im], 1.0/dk, u);
        if(K->calc_upar){
            grt_int_Pk_row(m, coef->uz, coef->uz_near, QWVz[im], zscale/dk, uz);
            grt_int_Pk_row(m, coef->ur, coef->ur_near, QWV[im], 1.0/dk, ur);
        }
        for(int v = 0; v < GRT_INTEG_NUM; ++v){
            K->sumJ[ir][im][v] += u[v];
            if(K->calc_upar){
                K->sumJz[ir][im][v] += uz[v];
                K->sumJr[ir][im][v] += ur[v];
            }
        }
    }
}

void grt_dcm_correction(size_t nr, const real_t *rs, real_t dk, const GRT_CONVERG_DCM_COEF *dcm, K_INTEG *K)
{
    for(size_t ir = 0; ir < nr; ++ir){
        real_t r = rs[ir];
        if(GRT_IS_ZERO(r)){
            continue;
        }

        real_t c  = 1.0 / r;  // 1/r
        real_t c2 = c * c;    // 1/r^2
        real_t c3 = c2 * c;   // 1/r^3

        // 常数项校正，三列依次为 m = 0, 1, 2，近场项不使用 m = 0
        // 单力源的核函数已包含测度 k
        const DCM_COEF force = {
            .u       = {  c,     c,       c},     // \int_0^\infty J_m(kr) dk
            .u_near  = {0.0,     c,   0.5*c},     // 1/r \int_0^\infty J_m(kr)/k dk

            .uz      = {0.0,    c2,    2*c2},     // \int_0^\infty k J_m(kr) dk
            .uz_near = {0.0,    c2,      c2},     // 1/r \int_0^\infty J_m(kr) dk

            .ur      = {-c2,   -c2,     -c2},     // \int_0^\infty k J_m'(kr) dk
            .ur_near = {0.0,   -c2, -0.5*c2}      // \int_0^\infty d/dr[J_m(kr)/(kr)] dk
        };

        // 力偶源的被积函数比单力源多一个 k
        const DCM_COEF couple = {
            .u       = {0.0,    c2,    2*c2},     // \int_0^\infty k J_m(kr) dk
            .u_near  = {0.0,    c2,      c2},     // 1/r \int_0^\infty J_m(kr) dk

            .uz      = {-c3,   0.0,    3*c3},     // \int_0^\infty k^2 J_m(kr) dk
            .uz_near = {0.0,    c3,    2*c3},     // 1/r \int_0^\infty k J_m(kr) dk

            .ur      = {0.0, -2*c3,   -4*c3},     // \int_0^\infty k^2 J_m'(kr) dk
            .ur_near = {0.0, -2*c3,   -2*c3}      // \int_0^\infty d/dr[J_m(kr)/r] dk
        };

        // 截止波数记为 K，深度导数扣除的是 k/K * F_z(K)，上式 uz 已计入 k
        add_moments(&force, &couple, dk, 1.0/dcm->kmax, dcm->QWV_cut, dcm->QWVz_cut, ir, K);
        if(!dcm->has_tail){
            continue;
        }

        // 尾项校正，提出 B/K^2 后记 W(k) = K^2/k^2 - 1，令 t = kr, x = Kr
        real_t x = dcm->kmax*r;
        real_t J0 = j0(x);
        real_t J1 = j1(x);
        real_t U, V;
        real_t Hneg = grt_bessel_tail(x, J0, J1, &U, &V);

        // H(p,m) = \int_x^\infty t^p J_m(t) dt
        // T(p,m) = \int_x^\infty (x^2/t^2 - 1) t^p J_m(t) dt = x^2 H(p-2,m) - H(p,m)
        // p = -1 仅用于单力源 m = 1 的近场项
        real_t Tneg = (J1 - U)/3.0 - Hneg;

        // 各行按幂次 p 排列，各列按阶数 m 排列
        const real_t H[2][3] = {
            {Hneg - J1,                J0,     Hneg + J1},
            {    -x*J1,  x*J0 + Hneg - J1, 2.0*J0 + x*J1}
        };
        real_t T[3][3] = {
            {           -U - H[0][0],  0.5*V - J0, 0.0},
            {                      V, U - H[0][0], 0.0},
            {2.0*x*J0 + U + H[0][0],    2.0*x*J1, 0.0}
        };
        // J_2 = 2 J_1/t - J_0
        T[0][2] = 2.0*Tneg    - T[0][0];
        T[1][2] = 2.0*T[0][1] - T[1][0];
        T[2][2] = 2.0*T[1][1] - T[2][0];

        // 径向导数对 J_m 或 J_m/t 分部积分，W(K) = 0，故下限的边界项为零
        DCM_COEF force_tail = {0};
        DCM_COEF couple_tail = {0};
        for(int m = 0; m <= GRT_MORDER_MAX; ++m){
            // 单力源
            force_tail.u[m]  = c  * T[0][m];                    // \int_K^\infty W(k) J_m(kr) dk
            force_tail.uz[m] = c2 * T[1][m];                    // \int_K^\infty W(k) k J_m(kr) dk
            force_tail.ur[m] = c2 * (T[0][m] + 2*H[0][m]);      // \int_K^\infty W(k) k J_m'(kr) dk

            // 力偶源
            couple_tail.u[m]  = c2 * T[1][m];                   // \int_K^\infty W(k) k J_m(kr) dk
            couple_tail.uz[m] = c3 * T[2][m];                   // \int_K^\infty W(k) k^2 J_m(kr) dk
            couple_tail.ur[m] = c3 * 2*H[1][m];                 // \int_K^\infty W(k) k^2 J_m'(kr) dk
        }

        // 单力源近场项，仅水平单力源有 m = 1 的贡献
        force_tail.u_near[1]  = c  * Tneg;                      // 1/r \int_K^\infty W(k) J_1(kr)/k dk
        force_tail.uz_near[1] = c2 * T[0][1];                   // 1/r \int_K^\infty W(k) J_1(kr) dk
        force_tail.ur_near[1] = c2 * (Tneg + 2*Hneg);           // \int_K^\infty W(k) d/dr[J_1(kr)/(kr)] dk

        // 力偶源近场项
        for(int m = 1; m <= GRT_MORDER_MAX; ++m){
            couple_tail.u_near[m]  = c2 * T[0][m];              // 1/r \int_K^\infty W(k) J_m(kr) dk
            couple_tail.uz_near[m] = c3 * T[1][m];              // 1/r \int_K^\infty W(k) k J_m(kr) dk
            couple_tail.ur_near[m] = c3 * 2*H[0][m];            // \int_K^\infty W(k) d/dr[J_m(kr)/r] dk
        }

        // QWVz_tail 已由 F_z(k)/k 拟合得到，校正时无需再除以 K
        add_moments(&force_tail, &couple_tail, dk, 1.0, dcm->QWV_tail, dcm->QWVz_tail, ir, K);
    }
}
