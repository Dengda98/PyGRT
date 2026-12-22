/**
 * @file   bessel.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 *
 * Bessel 函数及其有限区间幂矩和尾积分
 */

#include "grt/common/bessel.h"

void grt_bessel012(real_t x, real_t *bj0, real_t *bj1, real_t *bj2){
    *bj0 = j0(x);
    *bj1 = j1(x);
    *bj2 = jn(2, x);
}

void grt_besselp012(real_t x, real_t *bj0, real_t *bj1, real_t *bj2){
    real_t j0=*bj0;
    real_t j1=*bj1;
    real_t j2=*bj2;
    *bj0 = -j1;
    *bj1 = j0 - 1.0/x * j1;
    *bj2 = j1 - 2.0/x * j2;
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

real_t grt_bessel_tail(real_t x, real_t J0, real_t J1, real_t *U, real_t *V)
{
    if(x == 0.0){
        *U = 0.0;
        if(V != NULL){
            *V = 0.0;
        }
        return 1.0;
    }

    if(x > 32.0){
        // 对 -x^n H(-n,0) 和 x^n H(-n,1) 分部积分，避免大 x 下相近项相减
        real_t u = 0.0, v = 0.0;
        for(int n = 30; n >= 2; --n){
            real_t next = J1 - (n+1)*v/x;
            v = J0 + n*u/x;
            u = next;
        }
        *U = u;
        if(V != NULL){
            *V = 2.0*v;
        }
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
    *U = x*(x*(A + J1) - J0);
    if(V != NULL){
        // 常数为 log(2) - EulerGamma
        real_t D = 0.11593151565841245 - log(x) + chebyshev(d, sizeof(d)/sizeof(*d), y);
        *V = x*(x*D + J1);
    }
    return A + J1;
}

/* 以下计算有限区间上的求积矩，x = c + d*t，-1 <= t <= 1 */
enum {
    TAYLOR_MAX = 35,  ///< 中点 Taylor 展开的最高阶数
    POWER_MAX = 5     ///< 四次插值乘测度 k 后的最高幂次
};

/** 递推和逐项积分共用，最大分母为 TAYLOR_MAX + POWER_MAX + 2 */
static const real_t inv[TAYLOR_MAX+POWER_MAX+3] = {
    0.0, 1.0, 1.0/2, 1.0/3, 1.0/4, 1.0/5, 1.0/6, 1.0/7, 1.0/8, 1.0/9, 1.0/10,
    1.0/11, 1.0/12, 1.0/13, 1.0/14, 1.0/15, 1.0/16, 1.0/17, 1.0/18, 1.0/19, 1.0/20,
    1.0/21, 1.0/22, 1.0/23, 1.0/24, 1.0/25, 1.0/26, 1.0/27, 1.0/28, 1.0/29, 1.0/30,
    1.0/31, 1.0/32, 1.0/33, 1.0/34, 1.0/35, 1.0/36, 1.0/37, 1.0/38, 1.0/39, 1.0/40,
    1.0/41, 1.0/42
};

/**
 * 由 2*d^(P+1)/(P+2)! <= 1e-17 选取 Taylor 截断阶数
 * d <= 1 时多保留一阶，抵消径向导数中除以小相位的影响
 *
 * @param[in]  d  半相位增量，0 <= d <= 5
 * @return        最高次数 P
 */
static int taylor_degree(real_t d)
{
    static const real_t upper[] = {1e-4, 0.01, 0.125, 0.5, 1.0, 2.0, 3.0, 4.0};
    static const int degree[]   = {   4,    7,    11,  15,  19,  23,  27,  31};
    for(size_t i = 0; i < sizeof(upper)/sizeof(*upper); ++i){
        if(d <= upper[i]){
            return degree[i];
        }
    }
    return TAYLOR_MAX;
}

/**
 * 计算给定宗量的五个函数值，小宗量时直接展开 J0, J1/x, J2/x^2，避免 2*J1/x-J0 相消
 *
 * @param[in]   x  非负宗量
 * @param[out]  f  零阶 Taylor 系数
 */
static void bessel_values(real_t x, real_t f[GRT_BESSEL_NFUNC])
{
    if(x < 2.0){
        // 系数为 1/(j!)^2，以 z = -x^2/4 为变量，截断到 j = 12
        static const real_t coef[] = {
            1.0, 1.0, 1.0/4, 1.0/36, 1.0/576, 1.0/14400, 1.0/518400, 1.0/25401600,
            1.0/1625702400, 1.0/131681894400, 1.0/13168189440000, 1.0/1593350922240000, 1.0/229442532802560000
        };
        real_t z = -0.25*x*x;
        real_t a = 0.0, l = 0.0, s = 0.0;
        for(int j = 12; j >= 0; --j){
            real_t b = coef[j]/(2*(j+1));
            a = z*a + coef[j];
            l = z*l + b;
            s = z*s + b/(2*(j+2));
        }
        f[GRT_BESSEL_J0]        = a;
        f[GRT_BESSEL_J1]        = x*l;
        f[GRT_BESSEL_J2]        = x*x*s;
        f[GRT_BESSEL_J1_OVER_X] = l;
        f[GRT_BESSEL_J2_OVER_X] = x*s;
    } else {
        f[GRT_BESSEL_J0]        = j0(x);
        f[GRT_BESSEL_J1]        = j1(x);
        f[GRT_BESSEL_J1_OVER_X] = f[GRT_BESSEL_J1]/x;
        f[GRT_BESSEL_J2]        = 2*f[GRT_BESSEL_J1_OVER_X] - f[GRT_BESSEL_J0];
        f[GRT_BESSEL_J2_OVER_X] = f[GRT_BESSEL_J2]/x;
    }
}

/**
 * 逐项积分 t^p * t^n，仅 p+n 为偶数时有贡献
 *
 * @param[in]      n       Taylor 项的次数
 * @param[in]      f       五种权函数的第 n 阶系数
 * @param[in]      degree  需要的最高幂次，径向导数多用一阶
 * @param[in,out]  M       尚未乘区间半宽的幂矩
 */
static inline void add_taylor_term(int n, const real_t f[GRT_BESSEL_NFUNC], int degree, real_t M[][GRT_BESSEL_NFUNC])
{
    for(int p = n%2; p <= degree; p += 2){
        real_t w = 2*inv[n+p+1];
        for(int j = 0; j < GRT_BESSEL_NFUNC; ++j){
            M[p][j] += w*f[j];
        }
    }
}

/**
 * 小相位时在中点展开，系数已含 d^n/n!
 *
 * @param[in]      c       中点宗量
 * @param[in]      d       半相位增量
 * @param[in]      degree  所需的最高幂次
 * @param[in,out]  M       初始化为零，返回未乘区间半宽的幂矩
 */
static void taylor_moments(real_t c, real_t d, int degree, real_t M[][GRT_BESSEL_NFUNC])
{
    real_t f[GRT_BESSEL_NFUNC];
    bessel_values(c, f);
    add_taylor_term(0, f, degree, M);
    if(d == 0.0){
        return;
    }

    int P = taylor_degree(d);
    real_t q = d/c;
    real_t a = f[GRT_BESSEL_J0];
    real_t b = f[GRT_BESSEL_J1];
    real_t l = f[GRT_BESSEL_J1_OVER_X];
    real_t v = f[GRT_BESSEL_J2_OVER_X];
    if(q < 0.8){
        // A=J0, B=J1, L=J1/x, V=J2/x，最后一式由 x*V' = B-3*V 得到
        for(int n = 0; n < P; ++n){
            real_t step = d*inv[n+1];
            f[GRT_BESSEL_J0]        = -step*b;
            f[GRT_BESSEL_J1]        = step*(a-l);
            f[GRT_BESSEL_J2]        = step*(b-2*v);
            f[GRT_BESSEL_J1_OVER_X] = -step*v;
            f[GRT_BESSEL_J2_OVER_X] = q*inv[n+1]*(b-(n+3)*v);
            add_taylor_term(n+1, f, degree, M);
            a = f[GRT_BESSEL_J0];
            b = f[GRT_BESSEL_J1];
            l = f[GRT_BESSEL_J1_OVER_X];
            v = f[GRT_BESSEL_J2_OVER_X];
        }
        return;
    }

    // q 接近 1 时，V 的前向误差可按 (n+1)*(n+2)/2 放大
    // 先用 B'' = V-B 保存 B 的系数，再取 V 的第 P+1 阶系数为零，从高阶回代
    real_t B[TAYLOR_MAX+1];
    B[0] = b;
    B[1] = d*(a-l);
    for(int n = 0; n <= P-2; ++n){
        B[n+2] = d*d*inv[n+1]*inv[n+2]*(v-B[n]);
        v = q*inv[n+1]*(B[n]-(n+3)*v);
    }
    real_t next_v = B[P]*inv[P+3];
    real_t inv_q = c/d;
    for(int n = P-1; n >= 0; --n){
        v = (B[n] - (n+1)*inv_q*next_v)*inv[n+3];
        real_t step = d*inv[n+1];
        f[GRT_BESSEL_J0]        = -step*B[n];
        f[GRT_BESSEL_J1]        = B[n+1];
        f[GRT_BESSEL_J2]        = step*(B[n]-2*v);
        f[GRT_BESSEL_J1_OVER_X] = -step*v;
        f[GRT_BESSEL_J2_OVER_X] = next_v;
        add_taylor_term(n+1, f, degree, M);
        next_v = v;
    }
}

/**
 * 对 L = J1/x，递推 L[p+1] = (J1[p]-c*L[p])/d 在 c/d 大时会放大误差
 * 先消去 J0 和 J1 的矩，得到 L[p] = a[p] + b[p]*L[p+1]，再从高次回代
 *
 * @param[in]   c      中点宗量
 * @param[in]   d      半相位增量
 * @param[in]   left   左端点的函数值
 * @param[in]   right  右端点的函数值
 * @param[out]  L      J1/x 的普通矩
 */
static void backward_near_moments(real_t c, real_t d, const real_t *left, const real_t *right, real_t *L)
{
    // c/d > 3.5，额外回代 30 阶，按 (d/c)^30 估计截断误差
    enum { LAST = POWER_MAX + 30 };
    real_t a[LAST+1], b[LAST+1];
    // 进入第 p 步时，J0[p-1] = m0 + m1*L[p], J1[p-1] = v0 + v1*L[p]
    real_t m0 = 0.0, m1 = 0.0, v0 = 0.0, v1 = 0.0;
    for(int p = 0; p <= LAST; ++p){
        real_t sign = (p % 2) ? -1.0 : 1.0;
        // 分部积分给出 J0[p] = A + B*L[p], J1[p] = C + D*L[p]
        real_t A = (right[GRT_BESSEL_J1] - sign*left[GRT_BESSEL_J1] - p*v0)/d;
        real_t B = 1.0 - p*v1/d;
        real_t C = (sign*left[GRT_BESSEL_J0] - right[GRT_BESSEL_J0] + p*m0)/d;
        real_t D = p*m1/d;
        // 代入 c*L[p] + d*L[p+1] = J1[p]，再将两式改写为 L[p+1] 的一次式
        a[p] = C/(c-D);
        b[p] = -d/(c-D);
        m0 = A + B*a[p];
        m1 = B*b[p];
        v0 = C + D*a[p];
        v1 = D*b[p];
    }
    real_t value = 0.0;
    for(int p = LAST; p >= 0; --p){
        value = a[p] + b[p]*value;
        if(p <= POWER_MAX){
            L[p] = value;
        }
    }
}

/**
 * 大相位时由端点分部积分，计算量不随振荡次数增加
 *
 * @param[in]   a   左端波数
 * @param[in]   b   右端波数
 * @param[in]   r   震中距
 * @param[out]  M   已乘区间半宽的幂矩
 * @param[out]  Mr  幂矩的径向导数，不需要时传 NULL
 */
static void endpoint_moments(real_t a, real_t b, real_t r, GRT_BESSEL_QUARTIC M, GRT_BESSEL_QUARTIC Mr)
{
    real_t h = 0.5*(b-a);
    real_t mid = a+h;
    real_t c = mid*r;
    real_t d = h*r;
    real_t left[GRT_BESSEL_NFUNC], right[GRT_BESSEL_NFUNC], L[POWER_MAX+1];
    bessel_values(a*r, left);
    bessel_values(b*r, right);

    // L = J1/x，由 x*L = J1 得到相邻幂矩的递推关系
    bool backward = c > 3.5*d;
    if(backward){
        backward_near_moments(c, d, left, right, L);
    } else {
        real_t u;
        real_t ha = grt_bessel_tail(a*r, left[GRT_BESSEL_J0], left[GRT_BESSEL_J1], &u, NULL);
        real_t hb = grt_bessel_tail(b*r, right[GRT_BESSEL_J0], right[GRT_BESSEL_J1], &u, NULL);
        L[0] = (ha-hb)/d;
    }

    // J0 = J1' + L, J1 = -J0', J2 = 2*L - J0, J2/x = -L'
    real_t prev[GRT_BESSEL_NFUNC] = {0};
    for(int p = 0; p <= POWER_MAX; ++p){
        real_t sign = (p % 2) ? -1.0 : 1.0;
        if(!backward && p > 0){
            L[p] = (prev[GRT_BESSEL_J1] - c*L[p-1])/d;
        }
        real_t v[GRT_BESSEL_NFUNC];
        v[GRT_BESSEL_J0]        = (right[GRT_BESSEL_J1] - sign*left[GRT_BESSEL_J1] - p*prev[GRT_BESSEL_J1])/d + L[p];
        v[GRT_BESSEL_J1]        = (sign*left[GRT_BESSEL_J0] - right[GRT_BESSEL_J0] + p*prev[GRT_BESSEL_J0])/d;
        v[GRT_BESSEL_J2]        = 2*L[p] - v[GRT_BESSEL_J0];
        v[GRT_BESSEL_J1_OVER_X] = L[p];
        v[GRT_BESSEL_J2_OVER_X] = (sign*left[GRT_BESSEL_J1_OVER_X] - right[GRT_BESSEL_J1_OVER_X] + p*prev[GRT_BESSEL_J1_OVER_X])/d;
        for(int j = 0; j < GRT_BESSEL_NFUNC; ++j){
            M[p][j] = h*v[j];
            if(Mr != NULL){
                // r*partial_r F(kr) = k*partial_k F(kr)，对 k*t^p 分部积分
                Mr[p][j] = (b*right[j] - sign*a*left[j] - (p+1)*M[p][j] - p*mid*prev[j])/r;
            }
            prev[j] = v[j];
        }
    }
}

void grt_bessel_quartic_moments(real_t a, real_t b, real_t r, GRT_BESSEL_QUARTIC M, GRT_BESSEL_QUARTIC Mr)
{
    real_t h = 0.5*(b-a);
    real_t mid = a+h;
    real_t d = h*r;
    if(d > 5.0){
        endpoint_moments(a, b, r, M, Mr);
        return;
    }

    // 小相位下不对端点作差，径向导数中的 k = mid + h*t 需要额外一阶矩
    real_t T[POWER_MAX+2][GRT_BESSEL_NFUNC] = {0};
    taylor_moments(mid*r, d, POWER_MAX + (Mr != NULL), T);
    for(int p = 0; p <= POWER_MAX; ++p){
        real_t *v = M[p];
        for(int j = 0; j < GRT_BESSEL_NFUNC; ++j){
            v[j] = h*T[p][j];
        }
        if(Mr == NULL){
            continue;
        }

        real_t *z = Mr[p];
        if(r == 0.0){
            // 在原点仅 J1 和 J2/x 的导数非零
            real_t wk = (p % 2) ? 2*h*h/(p+2) : 2*h*mid/(p+1);
            z[GRT_BESSEL_J0]        = 0.0;
            z[GRT_BESSEL_J1]        = 0.5*wk;
            z[GRT_BESSEL_J2]        = 0.0;
            z[GRT_BESSEL_J1_OVER_X] = 0.0;
            z[GRT_BESSEL_J2_OVER_X] = 0.125*wk;
        } else {
            // x*(J1/x)' = -J2, x*(J2/x)' = J1 - 3*J2/x
            z[GRT_BESSEL_J0]        = -mid*v[GRT_BESSEL_J1] - h*h*T[p+1][GRT_BESSEL_J1];
            z[GRT_BESSEL_J1]        =  mid*v[GRT_BESSEL_J0] + h*h*T[p+1][GRT_BESSEL_J0] - v[GRT_BESSEL_J1]/r;
            z[GRT_BESSEL_J1_OVER_X] = -v[GRT_BESSEL_J2]/r;
            z[GRT_BESSEL_J2_OVER_X] = (v[GRT_BESSEL_J1] - 3*v[GRT_BESSEL_J2_OVER_X])/r;
            z[GRT_BESSEL_J2]        = 2*z[GRT_BESSEL_J1_OVER_X] - z[GRT_BESSEL_J0];
        }
    }
}
