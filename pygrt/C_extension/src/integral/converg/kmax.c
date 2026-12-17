/**
 * @file   kmax.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-06
 *
 * 根据核函数的收敛特征估计波数积分上限
 *
 */

#include <string.h>

#include "grt/integral/converg/kmax.h"
#include "grt/integral/converg/converg.h"

// 各判据共用的搜索起点和区间划分
#define GRT_KMAX_START          1.15    ///< 动态搜索从 1.15*omega/vmin 开始
#define GRT_KMAX_STEPS          200     ///< 等分搜索区间

// decay_zero 检查原始核或半解析余核是否趋于零
#define GRT_KMAX_ZERO_TOL       1e-5    ///< 趋零的归一化振幅阈值
#define GRT_KMAX_NOISE          1e-9    ///< 深度导数归一化后的容差下限

// 同深 DCM 的静态判据，decay_constant 检查相邻两点是否均接近参考上限处的核函数值
#define GRT_KMAX_CONSTANT_TOL   1e-5    ///< 静态核趋常数的归一化振幅阈值

// 同深 DCM 的动态判据，decay_constant 检查尾项 B/k^2 的大小及两次斜率估计的一致性
#define GRT_KMAX_TAIL_TOL       0.03    ///< 动态尾项 B/k^2 相对公共尺度的上限
#define GRT_KMAX_SLOPE_TOL      0.05    ///< 两段估计的 B 允许的相对偏差
#define GRT_KMAX_SLOPE_ABS      5e-4    ///< 弱分量允许的斜率偏差，按公共尺度归一化

/** 搜索积分上限时单个试算点的波数和核函数值 */
typedef struct {
    real_t k;           ///< 水平波数
    cplxChnlGrid QWV;   ///< 位移核
    cplxChnlGrid QWVz;  ///< 深度导数核
} KMAX_SAMPLE;

/**
 * 计算并保存一个试算点的核函数值
 *
 * @param[in,out]  mstat      模型状态
 * @param[in]      kerfunc    核函数
 * @param[in]      converg    搜索积分上限时启用的收敛方法
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in]      k          水平波数
 * @param[out]     sample     当前试算点
 */
static inline void sample_kernel(
    MODEL1D_STATE *mstat, GRT_KernelFunc kerfunc, const GRT_CONVERG_METHODS *converg, bool calc_upar, real_t k, KMAX_SAMPLE *sample)
{
    sample->k = k;
    kerfunc(mstat, k, sample->QWV, calc_upar, sample->QWVz);
    grt_converg_modify_kernel(converg, GRT_CONVERG_MASK_MODIFY_KMAX_KERNEL, k, sample->QWV, calc_upar, sample->QWVz);
}

/**
 * 径向导数多乘 k，深度导数按同一尺度检查
 *
 * @param[in]  value    位移核
 * @param[in]  value_z  深度导数核，未计算时传零
 * @param[in]  k        当前波数
 * @param[in]  tol      当前波数下的位移核容差
 */
static bool decay_zero(cplx_t value, cplx_t value_z, real_t k, real_t tol)
{
    return cabs(value) <= tol && cabs(value_z) <= k*tol;
}

/**
 * 同深静态解检查是否趋于常数，动态解在 1/k^2 坐标中比较两段斜率
 *
 * @param[in]  value      当前分量
 * @param[in]  prev       前一采样值
 * @param[in]  ref        独立复核值
 * @param[in]  ratio_ref  (k/k_ref)^2 - 1
 * @param[in]  scale      震源公共尺度
 * @param[in]  dynamic    是否为动态解
 * @param[in]  tail       由相邻两点估计的 B/k^2
 */
static bool decay_constant(cplx_t value, cplx_t prev, cplx_t ref, real_t ratio_ref, real_t scale, bool dynamic, cplx_t tail)
{
    real_t norm = GRT_MAX(scale, cabs(ref));
    if(!dynamic){
        real_t tol = GRT_KMAX_CONSTANT_TOL * norm;
        return cabs(value - ref) <= tol && cabs(prev - ref) <= tol;
    }

    cplx_t check = (ref - value) / ratio_ref;
    real_t amp = cabs(tail);
    return amp <= GRT_KMAX_TAIL_TOL * norm && cabs(tail - check) <= GRT_KMAX_SLOPE_ABS * norm + GRT_KMAX_SLOPE_TOL * amp;
}

/**
 * 按 F(k) = C + B/k^2 拟合相邻两点，深度导数先除以 k
 * 同深时使用独立点判断能否提前截断，不同深度触顶时直接取最后一段斜率
 *
 * @param[in]   mstat      当前频率的模型状态
 * @param[in]   cur        当前试算点
 * @param[in]   prev       前一试算点
 * @param[in]   ref        同深时的独立复核点，不同深度取 NULL
 * @param[in]   calc_upar  是否计算空间导数
 * @param[in]   scale      震源公共振幅尺度
 * @param[out]  dcm        截止点的核函数及尾项系数
 * @return                 是否选定当前截止点
 */
static bool estimate_tail(
    const MODEL1D_STATE *mstat, const KMAX_SAMPLE *cur, const KMAX_SAMPLE *prev, const KMAX_SAMPLE *ref,
    bool calc_upar, real_t scale, GRT_CONVERG_DCM_COEF *dcm)
{
    real_t rp = GRT_SQUARE(cur->k / prev->k) - 1.0;
    real_t rr = (ref != NULL) ? GRT_SQUARE(cur->k / ref->k) - 1.0 : 0.0;
    if(rp <= 0.0 || (ref != NULL && rr == 0.0)){
        return false;
    }

    const MODEL1D *mod = mstat->mod1d;
    bool liquid = mod->isLiquid[mod->isrc];
    bool dynamic = mstat->omega != 0.0;
    GRT_LOOP_ChnlGrid(im, c){
        if((liquid && im != GRT_SRC_M_EX_INDEX) || (GRT_SRC_M_ORDERS[im] == 0 && GRT_QWV_CODES[c] == 'v')){
            continue;
        }
        cplx_t value = cur->QWV[im][c];
        cplx_t last = prev->QWV[im][c];
        cplx_t tail = (last - value) / rp;
        if(ref != NULL && !decay_constant(value, last, ref->QWV[im][c], rr, scale, dynamic, tail)){
            return false;
        }
        dcm->QWV_tail[im][c] = tail;
        if(calc_upar){
            value = cur->QWVz[im][c] / cur->k;
            last = prev->QWVz[im][c] / prev->k;
            tail = (last - value) / rp;
            if(ref != NULL && !decay_constant(value, last, ref->QWVz[im][c]/ref->k, rr, scale, dynamic, tail)){
                return false;
            }
            dcm->QWVz_tail[im][c] = tail;
        }
    }

    dcm->has_tail = dynamic || (ref == NULL);
    dcm->kmax = cur->k;
    memcpy(dcm->QWV_cut, cur->QWV, sizeof(cplxChnlGrid));
    if(calc_upar){
        memcpy(dcm->QWVz_cut, cur->QWVz, sizeof(cplxChnlGrid));
    }
    return true;
}

real_t grt_predict_kmax(
    MODEL1D_STATE *mstat, GRT_KernelFunc kerfunc, GRT_CONVERG_METHODS *converg, bool calc_upar,
    real_t kmax_init, real_t kmax_low, real_t kmax_ref, size_t *Ncount)
{
    if(Ncount != NULL){
        *Ncount = 0;
    }
    bool use_dcm = GRT_CONVERGE_HAS_DCM(converg->enabled_mask);
    bool fit_at_limit = !use_dcm && GRT_CONVERGE_HAS_DCM(converg->requested_mask);

    real_t start = GRT_MAX(kmax_init, GRT_KMAX_START * kmax_low);
    if(kmax_init <= 0.0 || kmax_ref <= 0.0){
        return kmax_ref;
    }
    if(start >= kmax_ref){
        // 搜索起点已触顶时，在上限之前补一个采样点
        if(fit_at_limit){
            KMAX_SAMPLE prev, cur;
            sample_kernel(mstat, kerfunc, converg, calc_upar, kmax_ref*(1.0 - 1.0/GRT_KMAX_STEPS), &prev);
            sample_kernel(mstat, kerfunc, converg, calc_upar, kmax_ref, &cur);
            estimate_tail(mstat, &cur, &prev, NULL, calc_upar, 0.0, &converg->dcm);
            if(Ncount != NULL){
                *Ncount = 2;
            }
        }
        return kmax_ref;
    }

    const MODEL1D *mod = mstat->mod1d;
    bool liquid = mod->isLiquid[mod->isrc];
    bool dynamic = mstat->omega != 0.0;
    real_t scale = cabs(grt_static_kernel_scale(mstat));
    real_t kc = sqrt(scale);
    real_t step = (kmax_ref - start) / GRT_KMAX_STEPS;
    KMAX_SAMPLE samples[2], ref, anchor;

    size_t count = 0;
    if(use_dcm){
        sample_kernel(mstat, kerfunc, converg, calc_upar, kmax_ref, &ref);
        ++count;
    }

    real_t candidate = 0.0;
    real_t kmax = kmax_ref;
    for(int i = 0; i <= GRT_KMAX_STEPS; ++i){
        real_t k = (i == GRT_KMAX_STEPS) ? kmax_ref : start + i*step;
        KMAX_SAMPLE *cur = &samples[i%2];
        if(use_dcm && i == GRT_KMAX_STEPS){
            cur = &ref;
        } else {
            sample_kernel(mstat, kerfunc, converg, calc_upar, k, cur);
            ++count;
        }

        if(use_dcm){
            // 接近参考上限时改用已算过的远点复核，
            // 避免相邻两段过短，使尚未进入渐近区的平滑核也通过斜率检验
            if(i == 7*GRT_KMAX_STEPS/10){
                anchor = *cur;
            }
            const KMAX_SAMPLE *check = (dynamic && i >= 9*GRT_KMAX_STEPS/10) ? &anchor : &ref;
            if(i > 0 && estimate_tail(mstat, cur, &samples[(i-1)%2], check, calc_upar, scale, &converg->dcm)){
                kmax = k;
                break;
            }
            continue;
        }

        real_t tol = GRT_KMAX_ZERO_TOL;
        if(calc_upar){
            tol = GRT_MAX(GRT_KMAX_NOISE, tol * GRT_MIN(1.0, kc/k));
        }
        bool converged = true;
        GRT_LOOP_ChnlGrid(im, c){
            if((liquid && im != GRT_SRC_M_EX_INDEX) || (GRT_SRC_M_ORDERS[im] == 0 && GRT_QWV_CODES[c] == 'v')){
                continue;
            }
            if(!decay_zero(cur->QWV[im][c], calc_upar ? cur->QWVz[im][c] : 0.0, k, scale*tol)){
                converged = false;
                break;
            }
        }
        // 连续两点通过，后一点仅作复核
        if(converged && candidate > 0.0){
            kmax = candidate;
            break;
        }
        if(fit_at_limit && i == GRT_KMAX_STEPS){
            estimate_tail(mstat, cur, &samples[(i-1)%2], NULL, calc_upar, scale, &converg->dcm);
        }
        candidate = converged ? k : 0.0;
    }
    if(Ncount != NULL){
        *Ncount = count;
    }
    return kmax;
}
