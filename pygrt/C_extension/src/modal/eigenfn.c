/**
 * @file   eigenfn.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-07
 * 
 * 使用 广义反射透射系数矩阵 将某层的波场振幅传播到整个模型的物理层上下两侧，
 * 再计算任意深度的本征函数
 * 
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "grt/dynamic/layer.h"

#include "grt/common/matrix.h"
#include "grt/common/model.h"
#include "grt/common/const.h"

#include "grt/modal/secular.h"
#include "grt/modal/eigenfn.h"
#include "grt/modal/energy.h"
#include "grt/modal/modal_util.h"
#include "grt/modal/root.h"

/**
 * 从参考面向两端回代 Rayleigh 波，层内仅沿波的传播方向施加时延
 * @param[in]   model    分层模型
 * @param[in]   iref     参考层
 * @param[in]   path     递推时保存的各层矩阵
 * @param[in]   wave     参考面下侧振幅
 * @param[in]   other    固液参考面上侧或有限层底面振幅
 * @param[out]  below    各界面下侧振幅
 * @param[out]  above    各界面上侧振幅
 */
static void propagate_mode_Rayl(const MODEL1D *model, size_t iref, const MODAL_PATH *path,
                                const cplx_t wave[4], const cplx_t other[4], cplx_t (*below)[4], cplx_t (*above)[4])
{
    size_t last = model->n - 1;
    if(last == 1 && model->topbound == GRT_BOUND_HALFSPACE){
        // 没有有限夹层，匹配时已经求出接触面两侧的解
        memcpy(below[1], wave,  sizeof(below[1]));
        memcpy(above[1], other, sizeof(above[1]));
        return;
    }
    memcpy(below[iref], wave, sizeof(below[iref]));
    if(path->bottom_reference){
        memcpy(above[last], other, sizeof(above[last]));
    } else if(path->mixed){
        memcpy(above[iref], other, sizeof(above[iref]));
    }

    // 向上回代，固液参考面上侧的振幅由三阶匹配给出
    for(size_t i = iref; i-- > 0;){
        const RT_MATRIX *M = &path->layers[i];
        bool matched = path->mixed && i + 1 == iref;
        if(!matched){
            grt_cmat_vec_mul(2, M->invT, below[i+1], above[i+1]);
        }
        grt_cmat_vec_mul(2, M->TU, above[i+1], below[i]);
        grt_cmat_vec_mul(2, M->RU, below[i], below[i] + 2);
        if(!matched){
            grt_cmat_vec_mul(2, M->TD, below[i] + 2, above[i+1] + 2);
        }
    }

    // 向下回代，直接匹配的底面和有限边界外的占位行不再透射
    if(path->bottom_reference){
        return;
    }
    for(size_t i = iref; i < last; ++i){
        const RT_MATRIX *M = &path->layers[i];
        grt_cmat_vec_mul(2, M->TD, below[i] + 2, above[i+1] + 2);
        grt_cmat_vec_mul(2, M->RD, above[i+1] + 2, above[i+1]);
        if(i != iref){
            grt_cmat_vec_mul(2, M->TU, above[i+1], below[i]);
        }
        if(i + 1 < last || model->botbound == GRT_BOUND_HALFSPACE){
            grt_cmat_vec_mul(2, M->invT, above[i+1] + 2, below[i+1] + 2);
        }
    }
}


/**
 * 只在参考层所在的连续固体区段内回代 Love 波
 * @param[in]   model    分层模型
 * @param[in]   iref     参考层
 * @param[in]   path     固体区段和各层递推系数
 * @param[in]   wave     参考面下侧振幅
 * @param[out]  below    各界面下侧振幅
 * @param[out]  above    各界面上侧振幅
 */
static void propagate_mode_Love(const MODEL1D *model, size_t iref, const MODAL_PATH *path,
                                const cplx_t wave[2], cplx_t (*below)[2], cplx_t (*above)[2])
{
    if(path->constant){
        for(size_t i = path->first; i < path->end; ++i){
            below[i][1] = above[i+1][0] = 0.5;
        }
        return;
    }
    memcpy(below[iref], wave, sizeof(below[iref]));
    for(size_t i = iref; i-- > path->first;){
        const RT_MATRIX *M = &path->layers[i];
        above[i+1][0] = M->invTL * below[i+1][0];
        below[i][0]   = M->TUL   * above[i+1][0];
        below[i][1]   = M->RUL   * below[i][0];
        above[i+1][1] = M->TDL   * below[i][1];
    }
    for(size_t i = iref; i < path->end && i + 1 < model->n; ++i){
        const RT_MATRIX *M = &path->layers[i];
        above[i+1][1] = M->TDL * below[i][1];
        above[i+1][0] = M->RDL * above[i+1][1];
        if(i != iref){
            below[i][0] = M->TUL * above[i+1][0];
        }
        if(i + 1 < path->end){
            below[i+1][1] = M->invTL * above[i+1][1];
        }
    }
}


void grt_recover_mode(MODEL1D_STATE *state, DISPER_TYPE wtype, size_t ncols, real_t phase, size_t iref,
                      cplx_t (*below)[ncols], cplx_t (*above)[ncols])
{
    const MODEL1D *model = state->mod1d;
    if(!((wtype == GRT_DISPERSION_RAYL && ncols == GRT_RAYL_DIM) || (wtype == GRT_DISPERSION_LOVE && ncols == GRT_LOVE_DIM))){
        GRTRaiseError("Inconsistent wave type and modal dimension.");
    }
    memset(below, 0, model->n*sizeof(*below));
    memset(above, 0, (model->n + 1)*sizeof(*above));

    // 久期函数与波场回代共用一次递推，参考面两侧的初值由匹配方程确定
    MODAL_PATH path = {.layers = GRT_SAFE_CALLOC(model->n, sizeof(RT_MATRIX))};
    cplx_t wave[GRT_RAYL_DIM] = {0}, other[GRT_RAYL_DIM] = {0}, secular;
    grt_secular_state(state, phase, iref, wtype, &secular, wave, other, &path);
    if(wtype == GRT_DISPERSION_RAYL){
        propagate_mode_Rayl(model, iref, &path, wave, other, below, above);
    } else {
        propagate_mode_Love(model, iref, &path, wave, below, above);
    }
    GRT_SAFE_FREE_PTR(path.layers);
}


/** 在层内移动两个参考面，半空间只传播衰减方向 */
void grt_get_eigenfn_single_depth_Rayl(const MODEL1D_STATE *mstat, const cplx_t (*below)[4], const cplx_t (*above)[4],
                                       real_t depth, size_t iy, cplx_t state[4], cplx_t dz[2])
{
    const MODEL1D *model = mstat->mod1d;
    cplx_t E[2][2], u[2] = {0}, d[2] = {0};
    if(iy + 1 < model->n){
        grt_get_layer_delay_PSV(mstat, iy, fmax(0.0, model->Dep[iy+1] - depth), E, NULL);
        grt_cmat_vec_mul(2, E, above[iy+1], u);
    }
    if(iy != 0 || model->topbound != GRT_BOUND_HALFSPACE){
        grt_get_layer_delay_PSV(mstat, iy, fmax(0.0, depth - model->Dep[iy]), NULL, E);
        grt_cmat_vec_mul(2, E, below[iy]+2, d);
    }
    grt_get_layer_field_PSV(mstat, iy, u, d, state, dz);
}


void grt_get_eigenfn_single_depth_Love(const MODEL1D_STATE *mstat, const cplx_t (*below)[2], const cplx_t (*above)[2],
                                       real_t depth, size_t iy, cplx_t state[4], cplx_t *dz)
{
    const MODEL1D *model = mstat->mod1d;
    cplx_t u = 0.0, d = 0.0;
    if(!model->isLiquid[iy]){
        if(iy + 1 < model->n){
            u = above[iy+1][0]*grt_get_layer_delay_SH(mstat, iy, fmax(0.0, model->Dep[iy+1] - depth));
        }
        if(iy != 0 || model->topbound != GRT_BOUND_HALFSPACE){
            d = below[iy][1]*grt_get_layer_delay_SH(mstat, iy, fmax(0.0, depth - model->Dep[iy]));
        }
    }
    state[2] = state[3] = 0.0;
    grt_get_layer_field_SH(mstat, iy, u, d, state, dz);
}


void grt_get_eigenfn_depths_Rayl(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_RAYL_DIM], const cplx_t (*wave_above)[GRT_RAYL_DIM],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn)
{
    for(size_t iz = 0; iz < eigfnmet->nz; ++iz){
        grt_get_eigenfn_single_depth_Rayl(mstat, wave_below, wave_above, eigfnmet->zs[iz], eigfnmet->z_irefs[iz], eigfn->fn[iz], NULL);
    }
}


void grt_get_eigenfn_depths_Love(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_LOVE_DIM], const cplx_t (*wave_above)[GRT_LOVE_DIM],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn)
{
    for(size_t iz = 0; iz < eigfnmet->nz; ++iz){
        grt_get_eigenfn_single_depth_Love(mstat, wave_below, wave_above, eigfnmet->zs[iz], eigfnmet->z_irefs[iz], eigfn->fn[iz], NULL);
    }
}


void grt_get_eigenfn_depths(
    const MODEL1D_STATE *mstat, const DISPER_TYPE wtype, const size_t ncols, 
    const cplx_t (*wave_below)[ncols], const cplx_t (*wave_above)[ncols],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn)
{
    if(wtype == GRT_DISPERSION_RAYL && ncols == GRT_RAYL_DIM){
        grt_get_eigenfn_depths_Rayl(mstat, wave_below, wave_above, eigfnmet, eigfn);
    } 
    else if(wtype == GRT_DISPERSION_LOVE && ncols == GRT_LOVE_DIM) {
        grt_get_eigenfn_depths_Love(mstat, wave_below, wave_above, eigfnmet, eigfn);
    }
    else {
        GRTRaiseError("Wrong execution.");
    }
}


/**
 * 计算一个频率下的本征函数、能量积分和群速度，工作缓冲区由当前线程复用
 *
 * @param[in,out]  state                 当前线程的模型状态
 * @param[in,out]  result                本征函数结果
 * @param[in]      iw                    频率索引
 * @param[in]      ncols                 波场振幅维数
 * @param[in,out]  wave_below            物理界面下侧振幅缓冲区
 * @param[in,out]  wave_above            物理界面上侧振幅缓冲区
 */
static void compute_eigenfn_frequency(MODEL1D_STATE *state, EIGENFN_INFO *result, size_t iw, int ncols,
    cplx_t (*wave_below)[ncols], cplx_t (*wave_above)[ncols])
{
    real_t omega = PI2 * result->freqs[iw];
    EIGENV *roots = &result->eigv[iw];
    grt_update_mod1d_state_omega(state, omega, true);
    for(size_t ic = 0; ic < roots->n; ++ic){
        real_t phase = roots->c_roots[ic];
        EIGENFN *mode = &result->eigfn[iw][ic];
        grt_recover_mode(state, result->wtype, ncols, phase, roots->c_roots_iref[ic], wave_below, wave_above);
        if(mode->fn != NULL){
            grt_get_eigenfn_depths(state, result->wtype, ncols, wave_below, wave_above, result, mode);
        }
        grt_energy_integrals(state, result->wtype, ncols, wave_below, wave_above, result, mode);
        grt_normalize_eigenfn(result, iw, ic);
    }
}


/**
 * 偏移频率后重新计算相速度核，通过差分计算群速度核
 *
 * @param[in]      mod1d                原分层模型，副本用于微移频率计算
 * @param[in,out]  result               原频率的相速度核和群速度，写入群速度核
 * @param[in]      kernel_dz            与原结果一致的敏感核分段间距
 * @param[in]      shift                正频率偏移量，Hz
 */
static void compute_shifted_group_sensitivity(const MODEL1D *mod1d, EIGENFN_INFO *result, real_t kernel_dz, real_t shift)
{
    real_t *freqs = GRT_SAFE_CALLOC(result->nf, sizeof(real_t));
    for(size_t iw = 0; iw < result->nf; ++iw){
        freqs[iw] = result->freqs[iw] + shift;
    }
    size_t nmode = result->nmode > 0 ? result->modes[result->nmode - 1] + 1 : 0;
    EIGENV_INFO *roots = grt_init_eigenv_info(result->nf, freqs, result->wtype, nmode);
    GRT_SAFE_FREE_PTR(freqs);

    // 搜根会更新模型的参考频率，使用副本避免影响调用方或外层并行任务
    MODEL1D *shifted_model = grt_copy_mod1d(mod1d);

    // 阶次从原搜索区间内的第一个根开始编号，旧频散文件未保存区间时仍自动确定
    if(result->cmax > result->cmin){
        roots->manual_crange = true;
        roots->cmin = result->cmin;
        roots->cmax = result->cmax;
    }
    grt_compute_eigenv(shifted_model, roots, false);
    EIGENFN_INFO *shifted = GRT_SAFE_CALLOC(1, sizeof(*shifted));
    grt_filter_eigenfn_info(0, NULL, false, result->nmode, result->modes, roots, shifted);
    // 仅为选中的阶次补建偏移频率的参考层，内部差分计算不重复警告
    grt_prepare_eigenfn_iref(shifted_model, shifted, false);
    EIGENFN_OPTIONS options = {.phase_kernel = true, .kernel_dz = kernel_dz};
    grt_compute_eigenfn(shifted_model, shifted, &options);
    grt_group_sensitivity_difference(result, shifted);

    grt_free_eigenfn_info(shifted);
    grt_free_eigenv_info(roots);
    grt_free_mod1d(shifted_model);
}


void grt_prepare_eigenfn_iref(MODEL1D *mod1d, EIGENFN_INFO *result, bool warn_missing)
{
    bool missing = false;
    for(size_t iw = 0; iw < result->nf; ++iw){
        if(result->eigv[iw].n > 0 && result->eigv[iw].c_roots_iref == NULL){
            missing = true;
            break;
        }
    }
    if(!missing){
        return;
    }
    if(warn_missing){
        GRTRaiseWarning("Rebuilding missing GRT reference-layer indices (ciref) in memory for the selected frequencies and modes. "
                        "Use eigenv -I to save them for later runs.");
    }

    // 每个频率独占模型状态，已存在的参考层无需重复建立
    #pragma omp parallel for if(!omp_in_parallel()) schedule(guided) default(shared)
    for(size_t iw = 0; iw < result->nf; ++iw){
        EIGENV *eigv = &result->eigv[iw];
        if(eigv->n == 0 || eigv->c_roots_iref != NULL){
            continue;
        }
        MODEL1D_STATE *state = grt_init_mod1d_state(mod1d);
        grt_update_mod1d_state_omega(state, PI2 * result->freqs[iw], true);
        grt_build_eigenv_iref(state, result->wtype, GRT_EIGENV_RTOL, eigv);
        grt_free_mod1d_state(state);
    }
}


void grt_compute_eigenfn(MODEL1D *mod1d, EIGENFN_INFO *result, const EIGENFN_OPTIONS *options)
{
    bool top_halfspace = mod1d->topbound == GRT_BOUND_HALFSPACE;
    bool bottom_halfspace = mod1d->botbound == GRT_BOUND_HALFSPACE;
    if(options->kernel_dz < 0.0 || (options->nz > 0 && !options->zs)){
        GRTRaiseError("Invalid eigenfunction depth sampling.");
    }
    if(options->group_kernel_shift < 0.0){
        GRTRaiseError("Group-kernel frequency shift must be nonnegative.");
    }
    bool phase_kernel = options->phase_kernel || options->group_kernel;
    grt_prepare_eigenfn_iref(mod1d, result, true);
    const size_t NLAY = mod1d->n;

    // 本征函数默认在物理层界面采样，也可直接传入任意升序深度
    if(options->eigenfunctions){
        result->nz = options->nz > 0 ? options->nz : NLAY;
        result->zs = GRT_SAFE_CALLOC(result->nz, sizeof(real_t));
        result->z_irefs = GRT_SAFE_CALLOC(result->nz, sizeof(size_t));
        memcpy(result->zs, options->nz > 0 ? options->zs : mod1d->Dep, sizeof(real_t) * result->nz);
        size_t iref = 0;
        for(size_t iz = 0; iz < result->nz; ++iz){
            bool above_surface = result->zs[iz] < 0.0 && !top_halfspace;
            bool unordered_depth = iz > 0 && result->zs[iz] <= result->zs[iz - 1];
            if(above_surface){
                GRTRaiseError("Negative eigenfunction depths require an upper halfspace.");
            }
            if(unordered_depth){
                GRTRaiseError("Eigenfunction depths must be strictly ascending.");
            }
            while(iref + 1 < NLAY && mod1d->Dep[iref + 1] <= result->zs[iz]){
                ++iref;
            }
            if(!bottom_halfspace && result->zs[iz] > mod1d->Dep[NLAY - 1] + 1e-10*GRT_MAX(1.0, mod1d->Dep[NLAY - 1])){
                GRTRaiseError("Eigenfunction depth exceeds the finite bottom.");
            }
            result->z_irefs[iz] = !bottom_halfspace && iref == NLAY - 1 ? NLAY - 2 : iref;
        }
    }

    // 能量积分的默认分段为原物理层，指定 dz 时仅细分有限层
    if(options->kernel_dz == 0.0){
        result->cpar_nz = NLAY;
        result->cpar_zs = GRT_SAFE_CALLOC(NLAY, sizeof(real_t));
        result->cpar_z_irefs = GRT_SAFE_CALLOC(NLAY, sizeof(size_t));
        memcpy(result->cpar_zs, mod1d->Dep, sizeof(real_t) * NLAY);
        for(size_t iz = 0; iz < NLAY; ++iz){
            result->cpar_z_irefs[iz] = iz;
        }
    }
    else {
        for(size_t iy = 0; iy < NLAY; ++iy){
            real_t thk = mod1d->Thk[iy];
            real_t dz = options->kernel_dz;
            for(real_t h = 0.0; h < thk; h += dz){
                if(fabs(thk - h) < dz * 1e-5){
                    break;
                }
                size_t iz = result->cpar_nz++;
                result->cpar_zs = GRT_SAFE_REALLOC(result->cpar_zs, sizeof(real_t) * result->cpar_nz);
                result->cpar_z_irefs = GRT_SAFE_REALLOC(result->cpar_z_irefs, sizeof(size_t) * result->cpar_nz);
                result->cpar_zs[iz] = mod1d->Dep[iy] + h;
                result->cpar_z_irefs[iz] = iy;
                bool halfspace_layer = iy == NLAY - 1 || (iy == 0 && top_halfspace);
                if(halfspace_layer){
                    break;
                }
            }
        }
    }

    result->eigfn = GRT_SAFE_CALLOC(result->nf, sizeof(EIGENFN *));
    for(size_t iw = 0; iw < result->nf; ++iw){
        EIGENV *roots = &result->eigv[iw];
        result->eigfn[iw] = GRT_SAFE_CALLOC(roots->n, sizeof(EIGENFN));
        for(size_t ic = 0; ic < roots->n; ++ic){
            EIGENFN *mode = &result->eigfn[iw][ic];
            mode->eigenC = roots->c_roots[ic];
            if(options->eigenfunctions){
                mode->fn = GRT_SAFE_CALLOC(result->nz, sizeof(*mode->fn));
            }
            if(phase_kernel){
                mode->csens = GRT_SAFE_CALLOC(result->cpar_nz, sizeof(*mode->csens));
            }
            if(options->group_kernel){
                mode->usens = GRT_SAFE_CALLOC(result->cpar_nz, sizeof(*mode->usens));
            }
        }
    }

    // 外层已并行时，本次调用仅使用当前线程；否则按频率并行并复用每线程缓冲区
    int ncols = result->wtype == GRT_DISPERSION_RAYL ? GRT_RAYL_DIM : GRT_LOVE_DIM;
    #pragma omp parallel if(!omp_in_parallel())
    {
        MODEL1D_STATE *state = grt_init_mod1d_state(mod1d);
        cplx_t (*wave_below)[ncols] = GRT_SAFE_CALLOC(NLAY, sizeof(*wave_below));
        cplx_t (*wave_above)[ncols] = GRT_SAFE_CALLOC(NLAY + 1, sizeof(*wave_above));
        #pragma omp for schedule(guided)
        for(size_t iw = 0; iw < result->nf; ++iw){
            compute_eigenfn_frequency(state, result, iw, ncols, wave_below, wave_above);
        }
        GRT_SAFE_FREE_PTR(wave_below);
        GRT_SAFE_FREE_PTR(wave_above);
        grt_free_mod1d_state(state);
    }
    if(options->group_kernel){
        if(options->group_kernel_shift > 0.0){
            compute_shifted_group_sensitivity(mod1d, result, options->kernel_dz, options->group_kernel_shift);
        }
        else {
            grt_group_sensitivity(result);
        }
    }
}
