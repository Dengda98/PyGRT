/**
 * @file   dcm.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 *
 *     DCM 的校正系数
 *
 */

#include "grt/common/const.h"
#include "grt/integral/converg/dcm.h"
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

void grt_dcm_subtract_k0(
    const GRT_CONVERG_DCM_COEF *dcm, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_upar, cplxChnlGrid QWVz1)
{
    // 仅矩源位移和单力源深度导数的扣除项含 k 的一次项
    GRT_LOOP_ChnlGrid(im, c){
        if(GRT_SRC_M_INDEX_IS_FORCE(im)){
            QWV0[im][c] -= dcm->QWV_cut[im][c];
            if(calc_upar){
                QWVz1[im][c] -= dcm->QWVz_cut[im][c] / dcm->kmax;
            }
        } else {
            QWV1[im][c] -= dcm->QWV_cut[im][c];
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

/**
 * Clenshaw 递推，首项系数已减半
 *
 * @param[in]  coef  Chebyshev 系数
 * @param[in]  n     系数个数
 * @param[in]  y     映射到 [-1,1] 的自变量
 */
static real_t chebyshev(const real_t *coef, int n, real_t y)
{
    real_t b1 = 0.0, b2 = 0.0;
    for(int i = n-1; i > 0; --i){
        real_t b = 2.0*y*b1 - b2 + coef[i];
        b2 = b1;
        b1 = b;
    }
    return y*b1 - b2 + coef[0];
}

/**
 * 记 H(p,m) = \int_x^\infty t^p J_m(t) dt，返回 U = -x^2 H(-2,0), V = 2x^2 H(-2,1)
 *
 * @param[in]   x   截止点 Kr
 * @param[in]   J0  J_0(x)
 * @param[in]   J1  J_1(x)
 * @param[out]  U   第一无量纲函数
 * @param[out]  V   第二无量纲函数
 * @return          H(-1,1)，小 x 时直接保留该中间量以免相消
 */
static real_t tail_functions(real_t x, real_t J0, real_t J1, real_t *U, real_t *V)
{
    if(x > 32.0){
        // 对 -x^n H(-n,0) 和 x^n H(-n,1) 分部积分，避免大 x 下相近项相减
        real_t u = 0.0, v = 0.0;
        for(int n = 30; n >= 2; --n){
            real_t next = J1 - (n+1)*v/x;
            v = J0 + n*u/x;
            u = next;
        }
        *U = u;
        *V = 2.0*v;
        return (u/x + J0)/x;
    }

    // y = 2(x/32)^2 - 1，在 48 个 Chebyshev 根上高精度投影并截断
    // a = (1-H(0,0))/x, d = H(-1,0) + log(x/2) + EulerGamma
    static const real_t a[] = {
         1.07483486993093291e-01, -1.37444303090443226e-01,  1.08883227725300624e-01,
        -9.42462011111787623e-02,  8.19644316153487207e-02, -7.21051500164592990e-02,
         6.64507897992004382e-02, -5.70496974565890894e-02,  5.26016184857754365e-02,
        -4.83695244099194219e-02,  4.01122305548922559e-02, -3.56193686039318266e-02,
         3.41160577444341792e-02, -2.86185608190243010e-02,  1.89662307787219972e-02,
        -9.87703908042769640e-03,  4.13114496985947204e-03, -1.42165059299012315e-03,
         4.11039902737315055e-04, -1.01587845695242366e-04,  2.17682167938632592e-05,
        -4.09192636066357542e-06,  6.81452617911667829e-07, -1.01387168958592302e-07,
         1.35736927718195391e-08, -1.64551271940173310e-09,  1.81627603878498862e-10,
        -1.83424047054924471e-11,  1.70221250023506743e-12, -1.45731164347061810e-13,
         1.15506863460983616e-14, -8.50307504578081454e-16,  5.83086233315436360e-17,
        -3.73464134938079741e-18,  2.23976874550780785e-19, -1.26064660346398954e-20,
    };
    static const real_t d[] = {
         2.67708939135160273e+00,  9.61238664552128363e-01, -4.59198525752207209e-01,
         2.93934828323036579e-01, -2.09704572933426148e-01,  1.58890304907740448e-01,
        -1.27225423890629741e-01,  1.00320777588114959e-01, -8.36106063544627964e-02,
         7.03235612434362500e-02, -5.54467759568168170e-02,  4.61175190075530581e-02,
        -4.08337195165717204e-02,  3.24066094331720983e-02, -2.07842476490825781e-02,
         1.06124124974592490e-02, -4.38280179675507899e-03,  1.49518656057276563e-03,
        -4.29582469461826369e-04,  1.05664283949185789e-04, -2.25569315728818694e-05,
         4.22736559890685158e-06, -7.02249641267175579e-07,  1.04261717671028848e-07,
        -1.39334506685209746e-08,  1.68649619041068680e-09, -1.85897473631719056e-10,
         1.87509828274083502e-11, -1.73825895340883746e-12,  1.48673538711699649e-13,
        -1.17736173870289355e-14,  8.66031191758048684e-16, -5.93438182885489323e-17,
         3.79841729737193033e-18, -2.27662085484357485e-19,  1.28066232188941026e-20,
    };
    real_t y = x*x/512.0 - 1.0;
    real_t A = 1.0 - x*chebyshev(a, sizeof(a)/sizeof(*a), y);
    real_t D = 0.11593151565841245 - log(x) + chebyshev(d, sizeof(d)/sizeof(*d), y);  // 常数为 log(2) - EulerGamma
    *U = x*(x*(A + J1) - J0);
    *V = x*(x*D + J1);
    return A + J1;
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
        real_t Hneg = tail_functions(x, J0, J1, &U, &V);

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
