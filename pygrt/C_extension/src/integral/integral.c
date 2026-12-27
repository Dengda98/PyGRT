/**
 * @file   integral.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-18
 *
 * 动态解和静态解共用的九点自适应采样和分段四次插值积分
 */

#include <string.h>

#include "grt/common/bessel.h"
#include "grt/integral/integral.h"
#include "grt/integral/dcm.h"
#include "grt/integral/iostats.h"
#include "grt/integral/kernel.h"

#define MAIN_INTERVALS  11    ///< 主要波动区的初始等分数
#define WAVE_FACTOR     1.15  ///< 相对于模型最大体波波数的分界系数
#define WEAK_RATIO      1e-2  ///< 误差归一化时，局部振幅下限取参考尺度的比例

#define MAX_PENDING_INTERVALS  48       ///< 深度优先细分时允许暂存的右半区间数
#define MAX_KERNEL_EVALS       2000000  ///< 达到核函数求值次数上限后停止自适应细分

/**
 * 采样积分核并统计求值次数
 *
 * @param[in,out]  mstat      当前频率的模型状态
 * @param[in]      kerfunc    动态或静态核函数
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in]      k          采样波数
 * @param[out]     sample     核函数样点
 */
static void sample_kernel(MODEL1D_STATE *mstat, GRT_KernelFunc kerfunc, bool calc_upar, real_t k, GRT_KERNEL_SAMPLE *sample)
{
    sample->k = k;
    ++mstat->neval;
    kerfunc(mstat, k, sample->QWV, calc_upar, sample->QWVz);
}

/**
 * 将前五个等距样点原地扩展为九点，初始区间与二分后的子区间共用
 *
 * @param[in,out]  mstat      当前频率的模型状态
 * @param[in]      kerfunc    动态或静态核函数
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in,out]  s          按波数递增排列的样点
 * @return                    能否补齐四个中点，不能时保留原来的五点
 */
static bool fill_midpoints(MODEL1D_STATE *mstat, GRT_KernelFunc kerfunc, bool calc_upar, GRT_KERNEL_SAMPLE s[9])
{
    real_t mid[4];
    for(int j = 0; j < 4; ++j){
        mid[j] = 0.5*(s[j].k + s[j+1].k);
        if(mid[j] <= s[j].k || mid[j] >= s[j+1].k){
            return false;
        }
    }

    // 从后向前将已有五点移到偶数位置，补采四个中点
    for(int j = 4; j > 0; --j){
        s[2*j] = s[j];
        sample_kernel(mstat, kerfunc, calc_upar, mid[j-1], &s[2*j-1]);
    }
    return true;
}

/** 复数模的平方 */
static inline real_t norm2(cplx_t z)
{
    return GRT_SQUARE(creal(z)) + GRT_SQUARE(cimag(z));
}

/** 计算垂向波数的相位部分，远离传播区时避免相近数相减 */
static real_t vertical_phase(real_t k, cplx_t body2)
{
    real_t x = k*k - creal(body2);
    real_t y = cimag(body2);
    real_t r = hypot(x, y);
    return x > 0.0 ? fabs(y)/sqrt(2*(r+x)) : sqrt(0.5*(r-x));
}

/**
 * 每个有限层的单次往返相位在任一采样间隔内变化超过半周时强制二分
 *
 * @param[in]  state  当前频率的模型状态
 * @param[in]  s      九个等距采样点
 */
static bool has_phase_jump(const MODEL1D_STATE *state, const GRT_KERNEL_SAMPLE s[9])
{
    const MODEL1D *mod = state->mod1d;
    for(size_t j = 0; j+1 < mod->n; ++j){
        real_t h = mod->Thk[j];
        int nwaves = mod->isLiquid[j] ? 1 : 2;
        for(int wave = 0; wave < nwaves; ++wave){
            cplx_t z = wave ? state->layers[j].kb2 : state->layers[j].ka2;
            real_t left = vertical_phase(s[0].k, z);
            real_t right = vertical_phase(s[8].k, z);
            if(2*h*(left-right) <= PI){
                continue;
            }
            for(int i = 1; i <= 8; ++i){
                real_t q = (i == 8) ? right : vertical_phase(s[i].k, z);
                if(2*h*(left-q) > PI){
                    return true;
                }
                left = q;
            }
        }
    }
    return false;
}

/**
 * 在 [-1,1] 上按奇偶项分别求等距五点的四次插值系数
 *
 * @param[in]   f     第一个节点的核值地址
 * @param[in]   step  节点间的数组步长
 * @param[out]  a     按幂次递增排列的系数
 */
static void quartic_coefficients(const cplx_t *f, int step, cplx_t a[5])
{
    cplx_t even = 0.5*(f[4*step]+f[0]) - f[2*step];
    cplx_t odd  = 0.5*(f[4*step]-f[0]);
    a[0] = f[2*step];
    a[4] = (4.0/3)*(even - 2*(f[3*step]+f[step]-2*a[0]));
    a[3] = (4.0/3)*(odd - (f[3*step]-f[step]));
    a[2] = even - a[4];
    a[1] = odd  - a[3];
}

/**
 * 用偶数节点的四次插值检验奇数节点，弱分量允许的绝对误差下限为 tol * floor_amp
 *
 * @param[in]  f          单个分量的九个等距采样值
 * @param[in]  floor_amp  振幅下限
 * @param[in]  tol        相对误差容限
 */
static inline bool check_quartic(const cplx_t f[9], real_t floor_amp, real_t tol)
{
    real_t scale2 = GRT_SQUARE(floor_amp);
    for(int i = 0; i < 9; ++i){
        scale2 = fmax(scale2, norm2(f[i]));
    }
    cplx_t a[5];
    quartic_coefficients(f, 2, a);
    real_t limit2 = GRT_SQUARE(tol)*scale2;
    for(int i = 1; i < 8; i += 2){
        real_t t = (i-4)*0.25;
        cplx_t p = (((a[4]*t + a[3])*t + a[2])*t + a[1])*t + a[0];
        if(!(norm2(f[i]-p) <= limit2)){
            return false;
        }
    }
    return true;
}

/**
 * 以偶数节点的四次插值检验奇数节点，各分量独立归一化
 *
 * @param[in]  s             九个等距的积分核样点
 * @param[in]  depth         是否检查深度导数核
 * @param[in]  weight        深度导数的归一化权重，位移取 1
 * @param[in]  floor_amp     各分量的振幅下限
 * @param[in]  scale         单力源的振幅下限修正因子
 * @param[in]  scale_moment  矩源的振幅下限修正因子
 * @param[in]  tol           归一化误差容差
 */
static bool check_interpolation(const GRT_KERNEL_SAMPLE s[9], bool depth, real_t weight, const realChnlGrid floor_amp,
                                real_t scale, real_t scale_moment, real_t tol)
{
    GRT_LOOP_ChnlGrid(im, c){
        cplx_t f[9];
        for(int i = 0; i < 9; ++i){
            f[i] = depth ? weight*s[i].QWVz[im][c] : s[i].QWV[im][c];
        }
        real_t factor = GRT_SRC_M_INDEX_IS_FORCE(im) ? scale : scale_moment;
        if(!check_quartic(f, floor_amp[im][c]*factor, tol)){
            return false;
        }
    }
    return true;
}

/**
 * 计算含测度的插值多项式系数，各震中距共用
 *
 * @param[in]   s      半区间的五个等距样点
 * @param[in]   depth  是否计算深度导数核的系数
 * @param[out]  coef   按局部幂次递增排列的系数
 */
static void kernel_coefficients(const GRT_KERNEL_SAMPLE s[5], bool depth, cplxChnlGrid coef[6])
{
    real_t mid = s[2].k;
    real_t h = 0.5*(s[4].k-s[0].k);
    GRT_LOOP_ChnlGrid(im, c){
        cplx_t f[5], a[5];
        for(int i = 0; i < 5; ++i){
            f[i] = depth ? s[i].QWVz[im][c] : s[i].QWV[im][c];
        }
        quartic_coefficients(f, 1, a);

        // 单力源已含测度，矩源在插值后再乘 k = mid + h*t
        if(GRT_SRC_M_INDEX_IS_FORCE(im)){
            for(int p = 0; p < 5; ++p){
                coef[p][im][c] = a[p];
            }
            coef[5][im][c] = 0.0;
        } else {
            coef[0][im][c] = mid*a[0];
            for(int p = 1; p < 5; ++p){
                coef[p][im][c] = mid*a[p] + h*a[p-1];
            }
            coef[5][im][c] = h*a[4];
        }
    }
}

/**
 * 将含测度的多项式系数与 Bessel 幂矩相乘，按震源累加各积分项
 *
 * @param[in]      coef  位移或深度导数核的系数
 * @param[in]      M     Bessel 幂矩或其径向导数
 * @param[in,out]  sum   当前震中距的积分结果
 */
static void accumulate_polynomial(const cplxChnlGrid coef[6], const GRT_BESSEL_QUARTIC M, cplxIntegGrid sum)
{
    for(int p = 0; p <= 5; ++p){
        const real_t near_J[] = {0.0, M[p][GRT_BESSEL_J1_OVER_X], M[p][GRT_BESSEL_J2_OVER_X]};
        for(int im = 0; im < GRT_SRC_M_NUM; ++im){
            int m = GRT_SRC_M_ORDERS[im];
            cplx_t row[GRT_INTEG_NUM];
            grt_int_Pk_row(m, M[p], near_J, coef[p][im], row);
            GRT_LOOP_IntegRow(m, v){
                sum[im][v] += row[v];
            }
        }
    }
}

/**
 * 对五个样点覆盖的区间作四次插值并积分
 *
 * @param[in]      s           区间的五个等距样点
 * @param[in]      nr          震中距个数
 * @param[in]      rs          震中距数组
 * @param[in]      same_depth  震源和接收点是否等深
 * @param[in,out]  K           积分结果
 */
static void integrate_half(const GRT_KERNEL_SAMPLE s[5], size_t nr, const real_t *rs, bool same_depth, K_INTEG *K)
{
    cplxChnlGrid coef[6], coef_z[6];
    kernel_coefficients(s, false, coef);
    if(K->calc_upar){
        kernel_coefficients(s, true, coef_z);
    }

    for(size_t ir = 0; ir < nr; ++ir){
        bool zero = GRT_IS_ZERO(rs[ir]);
        if(zero && same_depth){
            continue;
        }
        real_t r = zero ? 0.0 : rs[ir];
        GRT_BESSEL_QUARTIC M, Mr;
        grt_bessel_quartic_moments(s[0].k, s[4].k, r, M, K->calc_upar ? Mr : NULL);
        accumulate_polynomial(coef, M, K->sumJ[ir]);
        if(K->calc_upar){
            accumulate_polynomial(coef_z, M, K->sumJz[ir]);
            accumulate_polynomial(coef, Mr, K->sumJr[ir]);
        }
    }
}


K_INTEG *grt_adaptive_integ(
    MODEL1D_STATE *mstat, size_t nr, const real_t *rs, real_t kmax, real_t tol, bool calc_upar,
    const char *statsdir, const char *suffix)
{
    K_INTEG *K = grt_init_K_INTEG(calc_upar, nr);
    if(kmax <= 0.0){
        return K;
    }

    const MODEL1D *mod = mstat->mod1d;
    bool same_depth = GRT_SAME_DEPTH(mod->depsrc, mod->deprcv);
    bool is_static = (mstat->omega == 0.0);
    GRT_KernelFunc kerfunc = is_static ? grt_static_kernel : grt_kernel;

    // 确定初始区间的分界波数和接收层的参考波数
    real_t k_split, k_rcv = 0.0;
    if(is_static){
        // 静态长路径对应低波数变化，从最深界面和两点深度确定首段
        real_t longest = 2*fmax(1.0, fmax(mod->Dep[mod->n-1], fmax(mod->depsrc, mod->deprcv)));
        k_split = fmin(kmax, 1.0/longest);
    } else {
        if(calc_upar){
            real_t v_rcv = mod->isLiquid[mod->ircv] ? mod->Va[mod->ircv] : mod->Vb[mod->ircv];
            k_rcv = cabs(mstat->omega)/v_rcv;
        }
        real_t hs = fmax(mod->depgap, GRT_MIN_DEPTH_GAP_SRC_RCV);
        k_split = fmin(kmax, fmax(WAVE_FACTOR*creal(mstat->omega)/mod->minV, 1.0/hs));
    }
    size_t n_initial = is_static ? 1 : MAIN_INTERVALS;
    if(kmax - k_split <= k_split/n_initial){
        k_split = kmax;
    }

    // 截止点既是末段右端点，也是 DCM 尾项拟合的起点
    GRT_KERNEL_SAMPLE tail[GRT_DCM_EXTRA_SAMPLES+1] = {0};
    const GRT_KERNEL_SAMPLE *cutoff = &tail[0];
    sample_kernel(mstat, kerfunc, calc_upar, kmax, &tail[0]);

    // 检查插值误差时，深度导数核按区间右端波数和接收层参考波数的较大者归一化
    realChnlGrid floor_QWV, floor_QWVz = {0};
    // 固体震源已提出 kb2，弱分量的参考振幅也由 |kb2| 变为 1
    // 静态解取 1，动态液体源保留 P 波势的尺度 |ka2|
    real_t scale_src = (!is_static && mod->isLiquid[mod->isrc]) ? cabs(mstat->layers[mod->isrc].ka2) : 1.0;
    real_t wz_cut = calc_upar ? 1.0/fmax(kmax, k_rcv) : 1.0;
    GRT_LOOP_ChnlGrid(im, c){
        floor_QWV[im][c] = WEAK_RATIO * fmax(scale_src, cabs(cutoff->QWV[im][c]));
        if(calc_upar){
            floor_QWVz[im][c] = WEAK_RATIO * fmax(scale_src, cabs(cutoff->QWVz[im][c])*wz_cut);
        }
    }

    FILE *fp_raw = NULL;
    if(statsdir != NULL){
        char *name = NULL;
        GRT_SAFE_ASPRINTF(&name, "%s/K%s", statsdir, suffix);
        fp_raw = GRTCheckOpenFile(name, "wb");
        GRT_SAFE_FREE_PTR(name);
    }

    // 先等分 [0, k_split]，之后波数逐次加倍，boundary 保存相邻初始区间共用的端点
    GRT_KERNEL_SAMPLE (*pending)[5] = GRT_SAFE_MALLOC(MAX_PENDING_INTERVALS * sizeof(*pending));
    GRT_KERNEL_SAMPLE boundary = {0};
    sample_kernel(mstat, kerfunc, calc_upar, 0.0, &boundary);
    real_t max_step = 0.0;
    // 同一次积分中，每种细分限制只在首次遇到时警告
    bool warned_evals = false, warned_midpoint = false, warned_depth = false;
    for(size_t i = 1; boundary.k < kmax; ++i){
        real_t left_k = boundary.k;
        real_t right_k;
        if(i < n_initial){
            right_k = k_split * i / n_initial;
        } else if(i == n_initial){
            right_k = k_split;
        } else {
            right_k = 2.0*left_k;
            // 若剩余区间不比本段长，直接将本段延伸至 kmax
            if(kmax-right_k <= right_k-left_k){
                right_k = kmax;
            }
        }

        // 初始区间只需补采三个内点和一个右端点，末段直接复用截止点
        GRT_KERNEL_SAMPLE s[9];
        s[0] = boundary;
        for(int j = 1; j < 4; ++j){
            real_t k = left_k + (right_k-left_k)*j/4;
            sample_kernel(mstat, kerfunc, calc_upar, k, &s[j]);
        }
        if(right_k == kmax){
            boundary = *cutoff;
        } else {
            sample_kernel(mstat, kerfunc, calc_upar, right_k, &boundary);
        }
        s[4] = boundary;

        int count = 0;
        while(true){
            // 无法补齐九点时，直接用原有五点积分
            int last = 4;
            if(!fill_midpoints(mstat, kerfunc, calc_upar, s)){
                if(!warned_midpoint){
                    GRTRaiseWarning("Cannot insert distinct midpoints on [%.17g, %.17g]. Integrating with the existing samples.", s[0].k, s[4].k);
                    warned_midpoint = true;
                }
            } else {
                last = 8;
                real_t scale = 1.0, scale_moment = 1.0;
                bool accepted = (is_static || !has_phase_jump(mstat, s)) && check_interpolation(s, false, 1.0, floor_QWV, scale, scale_moment, tol);
                if(accepted && calc_upar){
                    real_t wz = 1.0/fmax(s[8].k, k_rcv);
                    accepted = check_interpolation(s, true, wz, floor_QWVz, scale, scale_moment, tol);
                }

                if(!accepted){
                    if(count < MAX_PENDING_INTERVALS && mstat->neval < MAX_KERNEL_EVALS){
                        // 只暂存右半段，左半段的五个样点已在原位
                        memcpy(pending[count++], s+4, sizeof(*pending));
                        continue;
                    }

                    // 达到上限时保留九点积分，求值次数上限只限制二分，不截断后续区间
                    if(mstat->neval >= MAX_KERNEL_EVALS && !warned_evals){
                        GRTRaiseWarning("Kernel evaluation limit (%d) reached at k=%.17g. Continuing without further refinement.",
                                        MAX_KERNEL_EVALS, s[0].k);
                        warned_evals = true;
                    }
                    if(count >= MAX_PENDING_INTERVALS && !warned_depth){
                        GRTRaiseWarning("Subdivision limit (%d) reached on [%.17g, %.17g]. Accepting interval without meeting tolerance %g.",
                                        MAX_PENDING_INTERVALS, s[0].k, s[8].k, tol);
                        warned_depth = true;
                    }
                }
            }

            // 由大波数区的最大采样间隔确定 DCM 补采步长
            if(is_static || s[0].k >= k_split){
                max_step = fmax(max_step, (s[last].k-s[0].k)/last);
            }

            // K 文件沿用积分核的尺度，固体源不乘回 kb2，单力源写出时仍去掉测度 k
            // 跳过与前段共用的左端点，等深扣除只修改当前积分副本
            if(fp_raw != NULL){
                for(int j = 1; j <= last; ++j){
                    grt_write_stats(fp_raw, s[j].k, calc_upar ? s[j].QWVz : s[j].QWV);
                }
            }
            if(same_depth){
                for(int j = 0; j <= last; ++j){
                    grt_dcm_subtract_cutoff(cutoff, &s[j], calc_upar);
                }
            }

            integrate_half(s, nr, rs, same_depth, K);
            if(last == 8){
                integrate_half(s+4, nr, rs, same_depth, K);
            }
            if(count == 0){
                break;
            }
            memcpy(s, pending[--count], sizeof(*pending));
        }
    }
    GRT_SAFE_FREE_PTR(pending);

    // 从截止点向外逐次加倍采样间距，保留同尺度的积分核用于 DCM 尾项拟合
    real_t step = (max_step > 0.0) ? max_step : kmax/(4*MAIN_INTERVALS);
    for(int i = 1; i <= GRT_DCM_EXTRA_SAMPLES; ++i){
        sample_kernel(mstat, kerfunc, calc_upar, tail[i-1].k+step, &tail[i]);
        step *= 2.0;
        if(fp_raw != NULL){
            grt_write_stats(fp_raw, tail[i].k, calc_upar ? tail[i].QWVz : tail[i].QWV);
        }
    }
    grt_dcm_correct_tail(nr, rs, same_depth ? 0.0 : mod->depgap, tail, K);

    if(fp_raw != NULL){
        fclose(fp_raw);
    }
    return K;
}
