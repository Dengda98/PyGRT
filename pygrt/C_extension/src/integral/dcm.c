/**
 * @file   dcm.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 *
 * DCM 尾项的加权最小二乘拟合和非振荡求积
 *
 * 记截止波数为 K，补采宽度为 L，源检深度差为 d
 * 位移核 F 和深度导数核 F_z/k 分别按下式拟合
 *
 *     exp(-(k-K)*d) * [c0 + c1*(k-K)/L + c2*((K/k)^2-1)]
 *
 * d > 0 时三项都从 K 积到无穷，d = 0 时只保留常数项和逆平方项，
 * 其中常数项已从有限区间扣除，需从零开始补回
 */

#include "grt/common/bessel.h"
#include "grt/integral/dcm.h"

#define SHORT_SPAN  0.01  ///< 补采范围小于一个指数衰减尺度的 1% 时检查一次项

/** 尾项展开的基函数，公共衰减因子为 exp(-(k-K)*d) */
enum {
    TAIL_CONSTANT,     ///< 常数项，系数取截止值
    TAIL_LINEAR,       ///< (k-K)/L，L 为补采区间宽度
    TAIL_INV_SQUARE,   ///< (K/k)^2-1
    TAIL_NTERMS        ///< 展开项数
};

/** 每个基函数对应的复系数 */
typedef struct {
    cplxChnlGrid QWV;   ///< 位移核的系数
    cplxChnlGrid QWVz;  ///< 深度导数核除以 k 后的系数
} TAIL_COEF;

/** 各震源和分量共用的加权正交基 */
typedef struct {
    real_t decay[GRT_DCM_EXTRA_SAMPLES];       ///< exp(-t)，t = (k-K)*d
    real_t inv_square[GRT_DCM_EXTRA_SAMPLES];  ///< 逆平方项
    real_t linear[GRT_DCM_EXTRA_SAMPLES];      ///< 相对于逆平方项正交化后的一次项
    real_t inv_norm2;                          ///< 逆平方项的加权模平方
    real_t linear_norm2;                       ///< 正交化后一次项的加权模平方
    real_t projection;                         ///< 一次项在逆平方项上的投影系数
    bool use_linear;                           ///< 一次项能否与逆平方项分辨
    bool short_span;                           ///< 是否还需逐分量检验一次项的贡献
} TAIL_BASIS;

/**
 * 每个基函数的积分权重，行下标 p 为波数幂次，列下标 m 为 Bessel 阶数
 * 单力源用 p=0，矩源用 p=1，深度导数再多乘一个 k
 * 近场项的径向导数需用到 J_4，故普通项保留到四阶
 */
typedef struct {
    real_t J[3][5];                       ///< k^p J_m(kr) 的积分
    real_t near_J[3][GRT_MORDER_MAX+1];   ///< k^p J_m(kr)/(kr) 的积分，m > 0
    real_t Jr[2][GRT_MORDER_MAX+1];       ///< J 对 r 的导数
    real_t near_Jr[2][GRT_MORDER_MAX+1];  ///< near_J 对 r 的导数
} TAIL_WEIGHTS;

void grt_dcm_subtract_cutoff(const GRT_KERNEL_SAMPLE *cutoff, GRT_KERNEL_SAMPLE *sample, bool calc_upar)
{
    real_t zscale = sample->k / cutoff->k;
    GRT_LOOP_ChnlGrid(im, c){
        sample->QWV[im][c] -= cutoff->QWV[im][c];
        if(calc_upar){
            sample->QWVz[im][c] -= zscale * cutoff->QWVz[im][c];
        }
    }
}

// ==================== 尾项拟合 ====================

/**
 * 对逆平方项和一次项做加权正交化，各震源、分量和震中距共用
 *
 * @param[in]  samples  截止点及补采点
 * @param[in]  width    补采区间宽度 L
 * @param[in]  d        源检深度差
 * @return              以 exp(-t) 为权重的正交基，t = (k-K)*d
 */
static TAIL_BASIS build_basis(const GRT_KERNEL_SAMPLE *samples, real_t width, real_t d)
{
    TAIL_BASIS basis = {0};
    for(int i = 0; i < GRT_DCM_EXTRA_SAMPLES; ++i){
        real_t k = samples[i+1].k;
        real_t dk = k - samples[0].k;
        real_t q = dk/k;

        // (K/k)^2 - 1 = q*(q-2)，避免 k 接近 K 时相消
        basis.decay[i]      = exp(-dk*d);
        basis.inv_square[i] = q*(q-2.0);
        basis.linear[i]     = dk/width;
        basis.inv_norm2    += basis.decay[i]*GRT_SQUARE(basis.inv_square[i]);
        basis.projection   += basis.decay[i]*basis.inv_square[i]*basis.linear[i];
    }

    // 等深时没有指数衰减，不拟合一次项
    if(d == 0.0){
        return basis;
    }

    // 从一次项中扣除沿逆平方项的投影，两列近乎共线时仅拟合逆平方项
    basis.projection /= basis.inv_norm2;
    for(int i = 0; i < GRT_DCM_EXTRA_SAMPLES; ++i){
        basis.linear[i] -= basis.projection*basis.inv_square[i];
        basis.linear_norm2 += basis.decay[i]*GRT_SQUARE(basis.linear[i]);
    }
    basis.use_linear = basis.linear_norm2 > 1e-10*GRT_SQUARE(basis.projection)*basis.inv_norm2;
    basis.short_span = width*d < SHORT_SPAN;
    return basis;
}

/**
 * 对单个分量拟合 F - exp(-t)*F(K)，先求逆平方项，按需加入一次项
 * 残差平方的权重为 exp(t)，与基函数中的 exp(-t) 抵消，投影时直接使用 delta
 *
 * @param[in]   basis  共用的正交基
 * @param[in]   f      补采点处的 F 或 F_z/k
 * @param[in]   cut    截止点核值
 * @param[out]  slope  归一化一次项系数
 * @param[out]  inv    逆平方项系数
 */
static void fit_channel(const TAIL_BASIS *basis, const cplx_t *f, cplx_t cut, cplx_t *slope, cplx_t *inv)
{
    cplx_t delta[GRT_DCM_EXTRA_SAMPLES];
    cplx_t proj_inv = 0.0, proj_linear = 0.0;
    for(int i = 0; i < GRT_DCM_EXTRA_SAMPLES; ++i){
        delta[i] = f[i] - basis->decay[i]*cut;
        proj_inv += basis->inv_square[i]*delta[i];
        proj_linear += basis->linear[i]*delta[i];
    }
    *inv = proj_inv/basis->inv_norm2;
    *slope = 0.0;
    if(!basis->use_linear){
        return;
    }

    cplx_t linear = proj_linear/basis->linear_norm2;
    if(basis->short_span){
        // 短区间上仅当一次项的独立贡献超过拟合残差的 4 倍时才向外延拓
        real_t error = 0.0;
        for(int i = 0; i < GRT_DCM_EXTRA_SAMPLES; ++i){
            cplx_t residual = delta[i] - basis->decay[i]*(basis->inv_square[i]*(*inv) + basis->linear[i]*linear);
            error += creal(residual*conj(residual))/basis->decay[i];
        }
        if(basis->linear_norm2*creal(linear*conj(linear)) <= 16.0*error){
            return;
        }
    }

    // 将正交基上的系数换回原来的基函数
    *slope = linear;
    *inv -= basis->projection*linear;
}

/**
 * 固定常数项为截止值，位移核与 F_z/k 共用相同的拟合过程
 *
 * @param[in]   samples    截止点及补采点
 * @param[in]   width      补采区间宽度 L
 * @param[in]   d          源检深度差
 * @param[in]   calc_upar  是否计算空间导数
 * @param[out]  fit        各基函数的系数，调用前置零
 */
static void fit_tail(const GRT_KERNEL_SAMPLE *samples, real_t width, real_t d, bool calc_upar, TAIL_COEF fit[TAIL_NTERMS])
{
    const GRT_KERNEL_SAMPLE *cutoff = &samples[0];
    TAIL_COEF *constant = &fit[TAIL_CONSTANT];
    TAIL_COEF *linear   = &fit[TAIL_LINEAR];
    TAIL_COEF *inv      = &fit[TAIL_INV_SQUARE];
    GRT_LOOP_ChnlGrid(im, c){
        constant->QWV[im][c] = cutoff->QWV[im][c];
        if(calc_upar){
            constant->QWVz[im][c] = cutoff->QWVz[im][c]/cutoff->k;
        }
    }

    // 首个补采点已衰减到双精度舍入量级时，只保留截止值
    if(width == 0.0 || (samples[1].k-cutoff->k)*d > 36.0){
        return;
    }
    const TAIL_BASIS basis = build_basis(samples, width, d);
    GRT_LOOP_ChnlGrid(im, c){
        cplx_t u[GRT_DCM_EXTRA_SAMPLES], z[GRT_DCM_EXTRA_SAMPLES];
        for(int i = 0; i < GRT_DCM_EXTRA_SAMPLES; ++i){
            const GRT_KERNEL_SAMPLE *sample = &samples[i+1];
            u[i] = sample->QWV[im][c];
            if(calc_upar){
                z[i] = sample->QWVz[im][c]/sample->k;
            }
        }
        fit_channel(&basis, u, constant->QWV[im][c], &linear->QWV[im][c], &inv->QWV[im][c]);
        if(calc_upar){
            fit_channel(&basis, z, constant->QWVz[im][c], &linear->QWVz[im][c], &inv->QWVz[im][c]);
        }
    }
}

// ==================== 非等深的衰减尾积分 ====================

/**
 * 计算逆平方积分矩中的差商 B = (S_m-S_1)/(m^2-1), D = (U_m-U_1)/(m^2-1)
 * 其中 S_m = sinh(m*v)/m, U_m = (cosh(m*v)-1)/m^2
 *
 * @param[in]   m   Bessel 阶数
 * @param[in]   v   变换后的积分变量
 * @param[in]   ch  cosh(v)
 * @param[in]   sh  sinh(v)
 * @param[in]   S   当前阶的 S_m
 * @param[in]   U   当前阶的 U_m
 * @param[out]  B   S 的差商
 * @param[out]  D   U 的差商
 */
static void hyperbolic_differences(int m, real_t v, real_t ch, real_t sh, real_t S, real_t U, real_t *B, real_t *D)
{
    if(v < 0.15){
        // 直接从 v^3 和 v^4 开始累加，避免相近项相减，m=1 也适用
        real_t term = v*v/2.0;
        real_t sum = 1.0;
        *B = 0.0;
        *D = 0.0;
        for(int j = 1; j <= 8; ++j){
            *B += term*sum*v/(2*j+1);
            term *= v*v/((2*j+1)*(2*j+2));
            *D += term*sum;
            sum = m*m*sum + 1.0;
        }
    } else if(m == 1){
        *B = (v*ch-sh)/2.0;
        *D = v*sh/2.0 - U;
    } else {
        *B = (S-sh)/(m*m-1);
        *D = (U-(ch-1.0))/(m*m-1);
    }
}

/** 固定 K, d, r 后，所有 Laplace 求积节点共用的参数及端点值 */
typedef struct {
    real_t a;     ///< K*d
    real_t b;     ///< K*r
    real_t rho;   ///< hypot(a,b)
    real_t J[7];  ///< J_m(b)，计算 Q[5] 时需要 J[6]
    real_t Q[6];  ///< b*J_m'(b)
} LAPLACE_KERNEL;

/**
 * 在一个 Laplace 求积节点同时累加 T[0], T[-1], T[-2]
 * 令 z=a+s, h=hypot(z,b), v=log((z+h)/(a+rho))
 *
 * @param[in]      kernel  各节点共用的参数
 * @param[in]      s       积分变量
 * @param[in]      w       含 exp(-s) 的求积权重
 * @param[in,out]  T       指向零次矩的行指针
 */
static void add_laplace_node(const LAPLACE_KERNEL *kernel, real_t s, real_t w, real_t (*T)[6])
{
    // 有理化 h-rho 后计算 u = exp(v)-1，保留小 v 时的精度
    real_t a = kernel->a;
    real_t rho = kernel->rho;
    real_t z = a+s;
    real_t h = hypot(z, kernel->b);
    real_t u = s*(1.0+(z+a)/(h+rho))/(a+rho);
    real_t v = log1p(u);

    // cm 和 sm 从 m=0 开始递推，分别为 cosh(m*v) 和 sinh(m*v)
    real_t ch = 1.0 + 0.5*u*u/(1.0+u);
    real_t sh = 0.5*u*(2.0+u)/(1.0+u);
    real_t cm = 1.0, sm = 0.0;
    for(int m = 0; m < 6; ++m){
        real_t P = z/h*kernel->J[m];
        real_t Q = kernel->Q[m];
        real_t S = (m == 0) ? v : sm/m;
        real_t U = S*S/(cm+1.0);
        real_t B, D;
        hyperbolic_differences(m, v, ch, sh, S, U, &B, &D);

        T[0][m]  += w*(P*cm + Q*S)/rho;
        T[-1][m] += w*(P*S  + Q*U);
        T[-2][m] += w*(P*(rho*(U+D)+a*B) + Q*(rho*B+a*D));

        real_t next = ch*cm + sh*sm;
        sm = sh*cm + ch*sm;
        cm = next;
    }
}

/**
 * T[p][m] = int_1^inf exp(-a*(x-1))*x^p*J_m(b*x) dx
 * 将 Bessel 方程作 Laplace 变换，以 log(a+rho) 为自变量求解常系数方程，
 * 再对 Laplace 参数积分一遍和两遍分别得到 T[-1] 和 T[-2]，三者共用求积节点
 *
 * @param[in]      a  K*d
 * @param[in]      b  K*r
 * @param[in,out]  T  指向零次矩的行指针，幂次为 -2 到 3，调用前置零
 */
static void tail_moments(real_t a, real_t b, real_t (*T)[6])
{
    static const real_t node[] = {
        0.09501250983763744, 0.28160355077925891, 0.45801677765722739, 0.61787624440264375,
        0.75540440835500303, 0.86563120238783174, 0.94457502307323258, 0.98940093499164993
    };
    static const real_t weight[] = {
        0.18945061045506850, 0.18260341504492359, 0.16915651939500254, 0.14959598881657673,
        0.12462897125553387, 0.09515851168249278, 0.06225352393864789, 0.02715245941175409
    };

    // m=0,...,4 用于积分，m=5 用于与 m=4 配对递推
    real_t rho = hypot(a, b);
    LAPLACE_KERNEL kernel = {.a = a, .b = b, .rho = rho};
    for(int m = 0; m <= 6; ++m){
        kernel.J[m] = jn(m, b);
    }
    for(int m = 0; m < 6; ++m){
        kernel.Q[m] = m*kernel.J[m] - b*kernel.J[m+1];
    }

    // 分段使用 16 点 Gauss-Legendre 求积，首段按 rho 缩放，之后逐段扩展至 exp(-60)
    real_t left = 0.0;
    real_t right = fmin(rho, 8.0);
    while(left < 60.0){
        real_t half = 0.5*(right-left);
        for(int i = 0; i < 16; ++i){
            int j = i/2;
            real_t s = left + half*(1.0 + (i%2 ? node[j] : -node[j]));
            real_t w = half*weight[j]*exp(-s);
            add_laplace_node(&kernel, s, w, T);
        }
        left = right;
        right = fmin(60.0, 3.0*left);
    }

    // 对 x^p*J_m 和 x^p*J_(m+1) 分部积分，解系数矩阵为 [a,b;-b,a] 的二元方程
    for(int p = 1; p <= 3; ++p){
        for(int m = 0; m < 6; m += 2){
            real_t u = kernel.J[m]   + (p+m)*T[p-1][m];
            real_t v = kernel.J[m+1] + (p-m-1)*T[p-1][m+1];
            T[p][m]   = (a*u-b*v)/(rho*rho);
            T[p][m+1] = (b*u+a*v)/(rho*rho);
        }
    }
}

/**
 * 由无量纲尾积分 T[p][m] 构造三个基函数的积分权重
 *
 * @param[in]   cutoff  截止波数 K
 * @param[in]   width   补采区间宽度 L
 * @param[in]   d       源检深度差
 * @param[in]   r       震中距
 * @param[out]  W       各基函数的积分权重
 */
static void damped_weights(real_t cutoff, real_t width, real_t d, real_t r, TAIL_WEIGHTS W[TAIL_NTERMS])
{
    // 令 x = k/K，一次项为 K/L*(x-1)，逆平方项为 x^(-2)-1
    // p = 0,1,2，故所需幂次从 -2 到 3，将 T[0] 指向第三行
    real_t moments[6][6] = {0};
    real_t (*T)[6] = moments + 2;
    real_t b = GRT_IS_ZERO(r) ? 0.0 : cutoff*r;
    tail_moments(cutoff*d, b, T);

    // k^p dk = K^(p+1) x^p dx
    real_t scale = cutoff;
    real_t linear_scale = (width > 0.0) ? cutoff/width : 0.0;
    for(int p = 0; p <= 2; ++p){
        for(int m = 0; m <= 4; ++m){
            W[TAIL_CONSTANT].J[p][m]   = scale*T[p][m];
            W[TAIL_LINEAR].J[p][m]     = scale*linear_scale*(T[p+1][m]-T[p][m]);
            W[TAIL_INV_SQUARE].J[p][m] = scale*(T[p-2][m]-T[p][m]);
        }
        scale *= cutoff;
    }

    // 近场项用 J_m(kr)/(kr) = (J_(m-1)(kr)+J_(m+1)(kr))/(2*m)，r=0 时也适用
    for(int j = 0; j < TAIL_NTERMS; ++j){
        for(int p = 0; p <= 2; ++p){
            const real_t *J = W[j].J[p];
            W[j].near_J[p][1] = (J[0]+J[2])/2;
            W[j].near_J[p][2] = (J[1]+J[3])/4;
        }

        // 对 r 求导多乘一个 k，按相邻阶之差计算 J_m'
        for(int p = 0; p <= 1; ++p){
            const real_t *J = W[j].J[p+1];
            W[j].Jr[p][0]      = -J[1];
            W[j].Jr[p][1]      = (J[0]-J[2])/2;
            W[j].Jr[p][2]      = (J[1]-J[3])/2;
            W[j].near_Jr[p][1] = -(J[1]+J[3])/4;
            W[j].near_Jr[p][2] = (J[0]-J[4])/8;
        }
    }
}

// ==================== 等深的解析校正 ====================

/**
 * 补回有限区间已扣除的常数项及其在截止波数以外的延拓
 * 各行依次为 p = 0,1,2，各列依次为 m = 0,1,2
 *
 * @param[in]  r  非零震中距
 * @return        从零到无穷的常数项积分权重
 */
static TAIL_WEIGHTS constant_weights(real_t r)
{
    real_t c = 1.0/r;
    real_t c2 = c*c;
    real_t c3 = c2*c;

    // 每行正比于 r^(-p-1)，径向导数为该行乘 -(p+1)/r
    return (TAIL_WEIGHTS){
        .J = {
            {  c,   c,    c},
            {0.0,  c2, 2*c2},
            {-c3, 0.0, 3*c3}
        },
        .near_J = {
            {0.0,  c, 0.5*c},
            {0.0, c2,    c2},
            {0.0, c3,  2*c3}
        },
        .Jr = {
            {-c2,   -c2,   -c2},
            {0.0, -2*c3, -4*c3}
        },
        .near_Jr = {
            {0.0,   -c2, -0.5*c2},
            {0.0, -2*c3,   -2*c3}
        }
    };
}

/**
 * 等深时积分 W(k) = (K/k)^2 - 1，令 t = kr, x = Kr
 *
 * @param[in]  cutoff  截止波数 K
 * @param[in]  r       非零震中距
 * @return             从 K 到无穷的逆平方项积分权重
 */
static TAIL_WEIGHTS inverse_square_weights(real_t cutoff, real_t r)
{
    real_t x = cutoff*r;
    real_t J0 = j0(x);
    real_t J1 = j1(x);
    real_t U, V;
    real_t Hneg = grt_bessel_tail(x, J0, J1, &U, &V);

    // H[p][m] = int_x^inf t^p J_m(t) dt
    // T[p][m] = x^2 H[p-2][m] - H[p][m]
    // Hneg 和 Tneg 对应 p=-1, m=1，用于水平单力源的近场项和 J_2 的递推
    real_t Tneg = (J1 - U)/3.0 - Hneg;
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

    // 径向导数分部积分时 W(K)=0，得到 [(1-p)*T[p][m]+2*H[p][m]]/r^(p+2)
    // 近场项多除以 t，仅将 T 和 H 的行下标减一，系数 (1-p) 不变
    real_t c = 1.0/r;
    real_t c2 = c*c;
    real_t c3 = c2*c;
    TAIL_WEIGHTS weights = {0};
    for(int m = 0; m <= GRT_MORDER_MAX; ++m){
        weights.J[0][m]  = c*T[0][m];
        weights.J[1][m]  = c2*T[1][m];
        weights.J[2][m]  = c3*T[2][m];
        weights.Jr[0][m] = c2*(T[0][m] + 2*H[0][m]);
        weights.Jr[1][m] = c3*2*H[1][m];
    }
    weights.near_J[0][1]  = c*Tneg;
    weights.near_Jr[0][1] = c2*(Tneg + 2*Hneg);
    for(int m = 1; m <= GRT_MORDER_MAX; ++m){
        weights.near_J[1][m]  = c2*T[0][m];
        weights.near_J[2][m]  = c3*T[1][m];
        weights.near_Jr[1][m] = c3*2*H[0][m];
    }
    return weights;
}

// ==================== 组装并累加尾项 ====================

/**
 * 将一个基函数的拟合系数与对应权重相乘，等深与非等深共用
 *
 * @param[in]      W    当前基函数的积分权重
 * @param[in]      fit  当前基函数的拟合系数
 * @param[in]      ir   震中距下标
 * @param[in,out]  K    累积积分
 */
static void accumulate_tail(const TAIL_WEIGHTS *W, const TAIL_COEF *fit, size_t ir, K_INTEG *K)
{
    for(int im = 0; im < GRT_SRC_M_NUM; ++im){
        int p = GRT_SRC_M_INDEX_IS_FORCE(im) ? 0 : 1;
        int m = GRT_SRC_M_ORDERS[im];
        cplx_t u[GRT_INTEG_NUM], uz[GRT_INTEG_NUM], ur[GRT_INTEG_NUM];
        grt_int_Pk_row(m, W->J[p], W->near_J[p], fit->QWV[im], 1.0, u);
        if(K->calc_upar){
            // 深度导数拟合的是 F_z/k，用 p+1 恢复 k，径向导数直接对权重求导
            grt_int_Pk_row(m, W->J[p+1], W->near_J[p+1], fit->QWVz[im], 1.0, uz);
            grt_int_Pk_row(m, W->Jr[p],  W->near_Jr[p],  fit->QWV[im],  1.0, ur);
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

void grt_dcm_correct_tail(size_t nr, const real_t *rs, real_t d, const GRT_KERNEL_SAMPLE samples[GRT_DCM_EXTRA_SAMPLES+1], K_INTEG *K)
{
    real_t cutoff = samples[0].k;
    real_t width = samples[GRT_DCM_EXTRA_SAMPLES].k - cutoff;
    TAIL_COEF fit[TAIL_NTERMS] = {0};
    fit_tail(samples, width, d, K->calc_upar, fit);

    for(size_t ir = 0; ir < nr; ++ir){
        real_t r = rs[ir];
        if(d == 0.0){
            if(GRT_IS_ZERO(r)){
                continue;
            }
            const TAIL_WEIGHTS constant = constant_weights(r);
            const TAIL_WEIGHTS inv = inverse_square_weights(cutoff, r);
            accumulate_tail(&constant, &fit[TAIL_CONSTANT], ir, K);
            accumulate_tail(&inv, &fit[TAIL_INV_SQUARE], ir, K);
        } else {
            TAIL_WEIGHTS weights[TAIL_NTERMS] = {0};
            damped_weights(cutoff, width, d, r, weights);
            for(int j = 0; j < TAIL_NTERMS; ++j){
                accumulate_tail(&weights[j], &fit[j], ir, K);
            }
        }
    }
}
