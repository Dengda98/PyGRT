/**
 * @file   root_delta.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12
 *
 * 对分层介质的 Rayleigh 波和 Love 波均使用 Fast Delta Matrix 久期函数搜根
 * Rayleigh 波默认用自适应采样确定含根区间
 * Love 波默认根据 Sturm-Liouville 理论，通过位移节点计数划分含根区间，再对同一久期函数定位零点
 */

#include <stdio.h>
#include <stdlib.h>

#include "grt/common/search.h"
#include "grt/modal/root.h"
#include "grt/modal/root_delta.h"
#include "grt/modal/secular.h"

#define GRT_DELTA_MAX_DEPTH 20     ///< 自适应采样的最大细分深度
#define GRT_DELTA_MIN_WIDTH 1e-10  ///< 自适应采样的相对最小区间宽度

/** 单一频率的优化搜根状态，每个线程独立持有 */
typedef struct {
    MODEL1D_STATE *mstat;      ///< 当前频率的模型状态及评估计数
    const EIGENV_INFO *eigmet; ///< 搜根设置
    real_t **roots;           ///< 按相速度升序追加的根数组
    size_t n;                 ///< 已找到的根数
    size_t capacity;          ///< 根数组容量
} DELTA_SEARCH;

/**
 * 计算 Fast Delta Matrix 久期函数并累计求值次数
 *
 * @param[in,out]  search       当前频率的采样状态
 * @param[in]      c            采样点相速度
 * @return        原始实数久期函数值
 */
static real_t delta_evaluate(DELTA_SEARCH *search, real_t c)
{
    MODEL1D_STATE *mstat = search->mstat;
    ++mstat->neval;
    return grt_delta_secular(mstat->mod1d, creal(mstat->omega), c, search->eigmet->wtype);
}

/** Rayleigh 波和 Love 波共用的 Brent 回调，计算当前频率的 Fast Delta Matrix 久期函数 */
static real_t delta_brent_value(real_t c, void *context)
{
    return delta_evaluate(context, c);
}

/**
 * 按顺序处理一个已接受的小区间，仅在右端点记录零值，避免公共端点被重复处理
 * 首个采样点使用两端重合的区间单独处理
 *
 * @param[in,out]  search       当前频率的采样状态
 * @param[in]      a            左端点相速度
 * @param[in]      fa           左端点久期函数值
 * @param[in]      b            右端点相速度
 * @param[in]      fb           右端点久期函数值
 */
static void delta_process_bracket(DELTA_SEARCH *search, real_t a, real_t fa, real_t b, real_t fb)
{
    if(search->eigmet->print_sec){
        fprintf(stdout, "%.16e %.16e 0.0\n", b, fb);
        return;
    }
    real_t root;
    if(fb == 0.0){
        root = b;
    } else if(fa != 0.0 && signbit(fa) != signbit(fb)){
        // 复用采样端点，保持原有相速度区间精度，不以振幅阈值拒绝零点
        real_t xtol = GRT_EIGENV_DELTA_XTOL*GRT_MAX(1.0, 0.5*(a + b));
        if(!grt_brent_root(delta_brent_value, search, a, b, fa, fb, xtol, 128, &root)){
            GRTRaiseError("Brent root refinement did not converge in [%g, %g].", a, b);
        }
    } else {
        return;
    }
    if(search->n == 0 || root - (*search->roots)[search->n - 1] > search->eigmet->cgap){
        if(search->n == search->capacity){
            search->capacity = search->capacity == 0 ? 16 : 2*search->capacity;
            *search->roots = GRT_SAFE_REALLOC(*search->roots, search->capacity*sizeof(**search->roots));
        }
        (*search->roots)[search->n++] = root;
    }
}

/**
 * 五点构造三条二次曲线，以四分点的预测振幅跨度控制细分，先左后右深度优先搜根
 *
 * @param[in,out]  search       当前频率的采样状态
 * @param[in]      a            左端点相速度
 * @param[in]      fa           左端点久期函数值
 * @param[in]      m            中点相速度
 * @param[in]      fm           中点久期函数值
 * @param[in]      b            右端点相速度
 * @param[in]      fb           右端点久期函数值
 */
static void delta_adaptive_interval(DELTA_SEARCH *search,
    real_t a, real_t fa, real_t m, real_t fm, real_t b, real_t fb)
{
    typedef struct {
        real_t a, fa;  ///< 左端点及久期函数值
        real_t m, fm;  ///< 中点及久期函数值
        real_t b, fb;  ///< 右端点及久期函数值
        size_t depth;  ///< 当前细分深度
    } DELTA_INTERVAL;

    // 深度优先遍历每层最多保留一个右支，栈容量由最大细分深度限定
    DELTA_INTERVAL stack[GRT_DELTA_MAX_DEPTH + 1] = {{a, fa, m, fm, b, fb, 0}};
    size_t nstack = 1;
    while(nstack > 0){
        DELTA_INTERVAL interval = stack[--nstack];
        a = interval.a;  fa = interval.fa;
        m = interval.m;  fm = interval.fm;
        b = interval.b;  fb = interval.fb;
        size_t depth = interval.depth;
        if(!search->eigmet->print_sec && search->eigmet->nmode > 0 && search->n >= search->eigmet->nmode){
            break;
        }
        real_t q1 = 0.5*(a + m);
        real_t q3 = 0.5*(m + b);
        real_t f[5] = {fa, delta_evaluate(search, q1), fm, delta_evaluate(search, q3), fb};
        real_t c[5] = {a, q1, m, q3, b};
        real_t amplitudes[5];
        size_t changes = 0;
        for(size_t i = 0; i < 5; ++i){
            amplitudes[i] = fabs(f[i]);
            if(i > 0 && signbit(f[i]) != signbit(f[i - 1])){
                ++changes;
            }
        }
        qsort(amplitudes, 5, sizeof(*amplitudes), grt_compare_real_t);
        real_t scale = amplitudes[2];
        real_t maxabs = amplitudes[4];
        if(scale == 0.0){
            scale = maxabs;
        }

        // 同号区间按局部振幅平滑归一化，大振幅趋于正负 1，避免为拟合幅值变化过度加密
        // 已出现异号时沿用原函数，避免归一化在零点附近引入的曲率驱动额外细分
        real_t g[5];
        real_t gmin = 1e300, gmax = -1e300;
        for(size_t i = 0; i < 5; ++i){
            g[i] = maxabs == 0.0 ? 0.0 : (changes > 0 ? f[i]/maxabs : f[i]/hypot(f[i], scale));
            gmin = fmin(gmin, g[i]);
            gmax = fmax(gmax, g[i]);
        }
        // 母区间及左右半区间各拟合一条二次曲线，在两个四分点比较三者的振幅跨度
        // 半区间曲线向另一半区间外推一个四分步长，本轮不额外计算久期函数
        real_t p1 = 0.375*g[0] + 0.75*g[2] - 0.125*g[4];
        real_t p3 = -0.125*g[0] + 0.75*g[2] + 0.375*g[4];
        real_t left3 = g[0] - 3.0*g[1] + 3.0*g[2];
        real_t right1 = 3.0*g[2] - 3.0*g[3] + g[4];
        real_t spread1 = fmax(p1, fmax(g[1], right1)) - fmin(p1, fmin(g[1], right1));
        real_t spread3 = fmax(p3, fmax(g[3], left3)) - fmin(p3, fmin(g[3], left3));
        // 子区间曲线在另一四分点的残差放大系数为 3，据此保持误差阈值的尺度
        real_t error = fmax(spread1, spread3)/(3.0*fmax(1.0, gmax - gmin));
        real_t tolerance = search->eigmet->satol;
        bool split = error > tolerance;

        if(split && depth < GRT_DELTA_MAX_DEPTH && b - a > GRT_DELTA_MIN_WIDTH*fmax(1.0, m)){
            // 后进先出，先压右支再压左支，保持相速度升序处理
            stack[nstack++] = (DELTA_INTERVAL){m, f[2], q3, f[3], b, f[4], depth + 1};
            stack[nstack++] = (DELTA_INTERVAL){a, f[0], q1, f[1], m, f[2], depth + 1};
        } else {
            // 公共左端点已由前一区间处理，这里只向右推进四次
            for(size_t i = 1; i < 5; ++i){
                delta_process_bracket(search, c[i - 1], f[i - 1], c[i], f[i]);
                if(!search->eigmet->print_sec && search->eigmet->nmode > 0 && search->n >= search->eigmet->nmode){
                    break;
                }
            }
        }
    }
}

/**
 * 计算 Love 波的 Fast Delta Matrix 久期函数，同时由位移节点数得到累计零点数
 *
 * @param[in,out]  search       当前频率的采样状态
 * @param[in]      c            试探相速度
 * @param[out]     count        对应的累计根数
 * @return        实数久期函数值
 */
static real_t delta_love_evaluate(DELTA_SEARCH *search, real_t c, size_t *count)
{
    MODEL1D_STATE *mstat = search->mstat;
    ++mstat->neval;
    return grt_delta_love_secular(mstat->mod1d, creal(mstat->omega), c, count);
}

/** 在已预分配的 Love 根数组末尾追加一个根 */
static void delta_love_append(DELTA_SEARCH *search, real_t root)
{
    if(search->n == 0 || root - (*search->roots)[search->n - 1] > search->eigmet->cgap){
        (*search->roots)[search->n++] = root;
    }
}

/**
 * 用两端的累计零点数之差判断区间内有几根，继续划分含多根的区间
 * 单根区间优先用通用的 Brent 算法求 Fast Delta Matrix 久期函数的零点，必要时按计数二分
 * 左支先行，只计算请求的低阶根，每次中点求值由左右子区间共用
 *
 * @param[in,out]  search       当前频率的采样状态
 * @param[in]      a            区间左端点
 * @param[in]      fa           左端点久期函数值
 * @param[in]      low_count    左端点累计根数
 * @param[in]      b            区间右端点
 * @param[in]      fb           右端点久期函数值
 * @param[in]      high_count   右端点累计根数
 */
static void delta_love_interval(DELTA_SEARCH *search,
    real_t a, real_t fa, size_t low_count, real_t b, real_t fb, size_t high_count)
{
    typedef struct {
        real_t a, fa;        ///< 左端点及久期函数值
        size_t low_count;    ///< 左端点累计根数
        real_t b, fb;        ///< 右端点及久期函数值
        size_t high_count;  ///< 右端点累计根数
    } LOVE_INTERVAL;

    size_t capacity = 16;
    LOVE_INTERVAL *stack = GRT_SAFE_MALLOC(capacity*sizeof(*stack));
    stack[0] = (LOVE_INTERVAL){a, fa, low_count, b, fb, high_count};
    size_t nstack = 1;
    while(nstack > 0 && search->n < search->capacity){
        LOVE_INTERVAL interval = stack[--nstack];
        a = interval.a;  fa = interval.fa;  low_count = interval.low_count;
        b = interval.b;  fb = interval.fb;  high_count = interval.high_count;
        if(low_count == high_count){
            continue;
        }
        real_t mid = 0.5*(a + b);
        // 以左端点给出保守容差，确保单根加速不会放宽原有的相速度精度
        real_t xtol = GRT_EIGENV_DELTA_XTOL*GRT_MAX(1.0, a);
        if(high_count - low_count == 1){
            real_t root;
            // 计数已确认区间仅有一根，非零端点异号时可直接加速定位
            if(fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb) &&
               grt_brent_root(delta_brent_value, search, a, b, fa, fb, xtol, 128, &root)){
                delta_love_append(search, root);
                continue;
            }
            // 零值端点的计数归属可能有歧义，或 Brent 未收敛，按原有计数规则定位跳变
            for(size_t j = 0; j < 80; ++j){
                mid = 0.5*(a + b);
                if(b - a <= GRT_EIGENV_DELTA_XTOL*GRT_MAX(1.0, mid) || mid == a || mid == b){
                    break;
                }
                size_t count;
                delta_love_evaluate(search, mid, &count);
                if(count > low_count){
                    b = mid;
                } else {
                    a = mid;
                }
            }
            delta_love_append(search, 0.5*(a + b));
            continue;
        }
        if(b - a <= xtol || mid == a || mid == b){
            // 已达到速度分辨率，按计数逐根处理，并保留现有的相邻根间隔过滤
            for(size_t rank = low_count; rank < high_count && search->n < search->capacity; ++rank){
                delta_love_append(search, mid);
            }
            continue;
        }
        size_t count;
        real_t fm = delta_love_evaluate(search, mid, &count);
        if(count < low_count || count > high_count){
            GRTRaiseError("Love-wave node count is not monotone in [%g, %g]: %zu, %zu, %zu.", a, b, low_count, count, high_count);
        }
        // 仅保留含根区间，先压右支再压左支，复用同一次中点求值
        if(nstack + 2 > capacity){
            capacity *= 2;
            stack = GRT_SAFE_REALLOC(stack, capacity*sizeof(*stack));
        }
        if(count < high_count){
            stack[nstack++] = (LOVE_INTERVAL){mid, fm, count, b, fb, high_count};
        }
        if(low_count < count){
            stack[nstack++] = (LOVE_INTERVAL){a, fa, low_count, mid, fm, count};
        }
    }
    GRT_SAFE_FREE_PTR(stack);
}

/**
 * 对给定频率的 Fast Delta Matrix 久期函数搜根
 * 按设置选择固定采样或五点自适应采样，Love 波在默认搜根模式下用零点计数划分含根区间
 *
 * @param[in,out]  mstat        当前频率的模型状态，累计函数计算次数
 * @param[in]      eigmet       搜根设置
 * @param[out]     roots        当前模型的根，调用方释放
 * @return        根数
 */
static size_t delta_search_model(MODEL1D_STATE *mstat, const EIGENV_INFO *eigmet, real_t **roots)
{
    const MODEL1D *mod1d = mstat->mod1d;
    real_t omega = creal(mstat->omega);
    size_t last = mod1d->n - 1;
    real_t lo = eigmet->cmin;
    real_t hi = eigmet->cmax;
    // 搜索范围已按当前介质或 SH 固体区段裁剪，半空间临界速度取衰减侧
    for(size_t end = 0; end < 2; ++end){
        if((end == 0 ? mod1d->topbound : mod1d->botbound) == GRT_BOUND_HALFSPACE){
            size_t i = end == 0 ? 0 : last;
            real_t speed = mod1d->isLiquid[i] ? mod1d->Va[i] : mod1d->Vb[i];
            hi = fmin(hi, speed);
            if(eigmet->wtype == GRT_DISPERSION_RAYL){
                hi = fmin(hi, mod1d->Va[i]);
            }
        }
    }
    hi = nextafter(hi, 0.0);
    if(lo <= 0.0){
        lo = (mod1d->isLiquid[0] ? mod1d->Va[0] : mod1d->Vb[0])*1e-3;
    }
    if(lo >= hi){
        return 0;
    }
    DELTA_SEARCH search = {.mstat = mstat, .eigmet = eigmet, .roots = roots};
    if(eigmet->print_sec){
        fprintf(stdout, "# Fast Delta Matrix, f=%g\n", omega/PI2);
    }
    if(eigmet->uniform_dc > 0.0){
        // 固定网格仅计算 lo + i*dc，不补入层速度、中点或四分点
        // 搜根时仍细化异号括区，输出久期函数时仅记录网格点
        real_t a = lo;
        real_t fa = delta_evaluate(&search, a);
        delta_process_bracket(&search, a, fa, a, fa);
        for(size_t i = 1; ; ++i){
            if(!eigmet->print_sec && eigmet->nmode > 0 && search.n >= eigmet->nmode){
                break;
            }
            real_t b = lo + i*eigmet->uniform_dc;
            if(b > hi || b <= a){
                break;
            }
            real_t fb = delta_evaluate(&search, b);
            delta_process_bracket(&search, a, fa, b, fb);
            a = b;
            fa = fb;
        }
        return search.n;
    }
    if(eigmet->wtype == GRT_DISPERSION_LOVE && !eigmet->print_sec){
        // 累计计数之差给出搜索范围内的根数，同步保留端点的久期函数值供 Brent 使用
        size_t low_count, high_count;
        real_t fa = delta_love_evaluate(&search, lo, &low_count);
        bool root_at_lo = fa == 0.0;
        real_t left = lo;
        if(root_at_lo){
            left = nextafter(lo, hi);
            fa = delta_love_evaluate(&search, left, &low_count);
        }
        real_t fb = delta_love_evaluate(&search, hi, &high_count);
        if(high_count < low_count){
            GRTRaiseError("Love-wave node count decreases across the search range.");
        }
        search.capacity = high_count - low_count + root_at_lo;
        if(eigmet->nmode > 0){
            search.capacity = GRT_MIN(search.capacity, eigmet->nmode);
        }
        if(search.capacity > 0){
            *roots = GRT_SAFE_REALLOC(*roots, search.capacity*sizeof(**roots));
            if(root_at_lo){
                delta_love_append(&search, lo);
            }
            delta_love_interval(&search, left, fa, low_count, hi, fb, high_count);
        }
        return search.n;
    }
    // 与 GRT 共用经验公式生成初始网格，每个区间的估计根数增量不超过 0.5
    // 自适应过程会继续补入中点和四分点，这里不再额外均匀加密
    real_t freq = omega/PI2;
    real_t dc = (hi - lo)/(grt_get_approx_nroots(mod1d, freq, eigmet->wtype, hi) + 1.0);
    size_t capacity = 16;
    real_t *initial = GRT_SAFE_MALLOC(capacity*sizeof(*initial));
    size_t ni = 1;
    initial[0] = lo;
    real_t left = lo;
    real_t nleft = grt_get_approx_nroots(mod1d, freq, eigmet->wtype, left);
    while(left < hi){
        real_t right = GRT_MIN(left + dc, hi);
        real_t nright = grt_get_approx_nroots(mod1d, freq, eigmet->wtype, right);
        while(nright - nleft > 0.5){
            real_t mid = 0.5*(left + right);
            if(mid == left || mid == right){
                break;
            }
            right = mid;
            nright = grt_get_approx_nroots(mod1d, freq, eigmet->wtype, right);
        }
        if(ni == capacity){
            capacity *= 2;
            initial = GRT_SAFE_REALLOC(initial, capacity*sizeof(*initial));
        }
        initial[ni++] = right;
        left = right;
        nleft = nright;
    }

    // 在层速度处分段，覆盖垂直波数由实数变为虚数时的局部形态变化
    // Rayleigh 波补入 Vp 和 Vs，Love 波只补入 Vs；相同层速度只保留一次
    initial = GRT_SAFE_REALLOC(initial, (ni + 2*mod1d->n)*sizeof(*initial));
    size_t nmaterial = mod1d->botbound == GRT_BOUND_HALFSPACE ? mod1d->n : last;
    for(size_t i = 0; i < nmaterial; ++i){
        real_t vp = mod1d->Va[i];
        real_t vs = mod1d->Vb[i];
        if(eigmet->wtype == GRT_DISPERSION_RAYL && vp > lo && vp < hi){
            initial[ni++] = vp;
        }
        if(vs > lo && vs < hi){
            initial[ni++] = vs;
        }
    }
    qsort(initial, ni, sizeof(*initial), grt_compare_real_t);
    size_t unique = 1;
    for(size_t i = 1; i < ni; ++i){
        if(initial[i] > initial[unique - 1]){
            initial[unique++] = initial[i];
        }
    }
    ni = unique;

    real_t a = initial[0];
    real_t fa = delta_evaluate(&search, a);
    delta_process_bracket(&search, a, fa, a, fa);
    for(size_t i = 1; i < ni; ++i){
        if(!eigmet->print_sec && eigmet->nmode > 0 && search.n >= eigmet->nmode){
            break;
        }
        real_t b = initial[i];
        real_t m = 0.5*(a + b);
        real_t fm = delta_evaluate(&search, m);
        real_t fb = delta_evaluate(&search, b);
        delta_adaptive_interval(&search, a, fa, m, fm, b, fb);
        a = b;
        fa = fb;
    }
    GRT_SAFE_FREE_PTR(initial);
    return search.n;
}

/**
 * 在给定频率下搜根，按需选择适合后续本征函数计算的参考层
 *
 * @param[in,out]  mstat        当前频率的模型状态，累计函数计算次数
 * @param[in]      options      搜根设置
 * @param[out]     eigv         当前频率的本征值
 */
void grt_delta_roots_single_freq(MODEL1D_STATE *mstat, const EIGENV_INFO *options, EIGENV *eigv)
{
    eigv->n = delta_search_model(mstat, options, &eigv->c_roots);
    if(options->nmode > 0){
        eigv->n = GRT_MIN(eigv->n, options->nmode);
    }
    if(options->build_iref){
        grt_build_eigenv_iref(mstat, options->wtype, options->rtol, eigv);
    }
}
