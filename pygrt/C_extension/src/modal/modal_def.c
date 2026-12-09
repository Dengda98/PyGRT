/**
 * @file   modal_def.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-01
 * 
 *                   
 */

#include <string.h>

#include "grt/modal/modal_def.h"
#include "grt/common/search.h"

EIGENV_INFO *grt_init_eigenv_info(size_t nf, const real_t *freqs, DISPER_TYPE wtype, size_t nmode)
{
    if(nf == 0 || !freqs || (wtype != GRT_DISPERSION_RAYL && wtype != GRT_DISPERSION_LOVE)){
        GRTRaiseError("Invalid eigenvalue input.");
    }
    bool ascending = nf < 2 || freqs[1] > freqs[0];
    for(size_t iw = 0; iw < nf; ++iw){
        if(!(freqs[iw] > 0.0) || (iw > 0 && (ascending ? freqs[iw] <= freqs[iw - 1] : freqs[iw] >= freqs[iw - 1]))){
            GRTRaiseError("Frequencies must be positive and strictly monotonic.");
        }
    }
    EIGENV_INFO *result = GRT_SAFE_CALLOC(1, sizeof(*result));
    result->nf = nf;
    result->freqs = GRT_SAFE_CALLOC(nf, sizeof(real_t));
    memcpy(result->freqs, freqs, sizeof(real_t) * nf);
    result->nmode = nmode;
    result->wtype = wtype;
    result->use_opt = true;
    // satol 和 cgap 留零，待确定实际方法后设置默认值
    result->rtol = GRT_EIGENV_RTOL;
    result->vgap = GRT_EIGENV_VGAP;
    result->eigv = GRT_SAFE_CALLOC(nf, sizeof(EIGENV));
    return result;
}


EIGENFN_INFO *grt_init_eigenfn_info(const EIGENV_INFO *eigmet)
{
    EIGENFN_INFO *result = GRT_SAFE_CALLOC(1, sizeof(*result));
    grt_filter_eigenfn_info(0, NULL, false, 0, NULL, eigmet, result);
    return result;
}


void grt_free_eigenv(EIGENV *eigv)
{
    GRT_SAFE_FREE_PTR(eigv->c_roots);
    GRT_SAFE_FREE_PTR(eigv->c_roots_iref);
    GRT_SAFE_FREE_PTR(eigv->u_roots);
}

void grt_free_eigenv_info(EIGENV_INFO *eigmet)
{
    GRT_SAFE_FREE_PTR(eigmet->freqs);
    GRT_SAFE_FREE_PTR(eigmet->modes);
    for(size_t i = 0; i < eigmet->nf; ++i){
        grt_free_eigenv(eigmet->eigv + i);
    }
    GRT_SAFE_FREE_PTR(eigmet->eigv);
    GRT_SAFE_FREE_PTR(eigmet);
}


void grt_free_eigenfn_info(EIGENFN_INFO *eigfnmet)
{
    if(eigfnmet == NULL) return;

    GRT_SAFE_FREE_PTR(eigfnmet->freqs);
    GRT_SAFE_FREE_PTR(eigfnmet->modes);
    GRT_SAFE_FREE_PTR(eigfnmet->zs);
    GRT_SAFE_FREE_PTR(eigfnmet->z_irefs);
    GRT_SAFE_FREE_PTR(eigfnmet->cpar_zs);
    GRT_SAFE_FREE_PTR(eigfnmet->cpar_z_irefs);

    for(size_t iw = 0; iw < eigfnmet->nf; ++iw){
        if(eigfnmet->eigv != NULL){
            grt_free_eigenv(eigfnmet->eigv + iw);
        }
        if(eigfnmet->eigfn != NULL && eigfnmet->eigfn[iw] != NULL){
            size_t nmode = (eigfnmet->eigv != NULL)? eigfnmet->eigv[iw].n : 0;
            for(size_t ic = 0; ic < nmode; ++ic){
                GRT_SAFE_FREE_PTR(eigfnmet->eigfn[iw][ic].fn);
                GRT_SAFE_FREE_PTR(eigfnmet->eigfn[iw][ic].csens);
                GRT_SAFE_FREE_PTR(eigfnmet->eigfn[iw][ic].usens);
            }
            GRT_SAFE_FREE_PTR(eigfnmet->eigfn[iw]);
        }
    }

    GRT_SAFE_FREE_PTR(eigfnmet->eigv);
    GRT_SAFE_FREE_PTR(eigfnmet->eigfn);
    GRT_SAFE_FREE_PTR(eigfnmet);
}


void grt_filter_eigenfn_info(
    const size_t nf, const real_t *freqs, const bool def_freq_range, 
    const size_t nmode, const size_t *modes, 
    const EIGENV_INFO *eigmet, EIGENFN_INFO *eigfnmet)
{
    // 先申请全部内存，然后再缩
    eigfnmet->nf = 0;
    eigfnmet->freqs = GRT_SAFE_CALLOC(eigmet->nf, sizeof(real_t));
    eigfnmet->nmode = 0;
    eigfnmet->modes = GRT_SAFE_CALLOC(eigmet->nmode, sizeof(size_t));
    eigfnmet->eigv = GRT_SAFE_CALLOC(eigmet->nf, sizeof(EIGENV));
    eigfnmet->wtype = eigmet->wtype;
    eigfnmet->cmin = eigmet->cmin;
    eigfnmet->cmax = eigmet->cmax;

    const real_t *in_freqs = eigmet->freqs;

    // 筛选阶次
    // 保存特定阶次在原数组中的索引位置
    size_t *idxs_modes = GRT_SAFE_CALLOC(eigmet->nmode, sizeof(size_t));
    for(size_t i = 0; i < eigmet->nmode; ++i){
        bool match = false;
        if(modes == NULL){
            match = true;
        }
        else{
            match = (grt_findElement_size_t(modes, nmode, eigmet->modes[i]) >= 0);
        }
        
        if(match){
            idxs_modes[eigfnmet->nmode] = i;
            eigfnmet->modes[eigfnmet->nmode] = eigmet->modes[i];
            eigfnmet->nmode++;
        }

    }
    eigfnmet->modes = GRT_SAFE_REALLOC(eigfnmet->modes, sizeof(size_t)*eigfnmet->nmode);
    idxs_modes = GRT_SAFE_REALLOC(idxs_modes, sizeof(size_t)*eigfnmet->nmode);

    // 筛选频率
    const real_t freq_tol = 1e-8;  // Hz
    for(size_t iw = 0; iw < eigmet->nf; ++iw){
        bool match = false;
        
        if(freqs == NULL){
            match = true;
        }
        else if(def_freq_range){
            match = (in_freqs[iw] >= freqs[0] - freq_tol && in_freqs[iw] <= freqs[1] + freq_tol);
        }
        else {
            size_t idx = grt_findClosest_real_t(freqs, nf, in_freqs[iw]);
            match = (fabs(freqs[idx] - in_freqs[iw]) < freq_tol);
        }
        
        if(! match) continue;

        eigfnmet->freqs[eigfnmet->nf] = in_freqs[iw];

        // 写入频散
        EIGENV *eigvtmp = &eigfnmet->eigv[eigfnmet->nf];
        const EIGENV *in_eigv = &eigmet->eigv[iw];
        eigvtmp->c_roots = GRT_SAFE_CALLOC(eigmet->nmode, sizeof(real_t));
        eigvtmp->u_roots  = GRT_SAFE_CALLOC(eigmet->nmode, sizeof(real_t));
        if(in_eigv->c_roots_iref != NULL){
            eigvtmp->c_roots_iref = GRT_SAFE_CALLOC(eigmet->nmode, sizeof(size_t));
        }
        eigvtmp->n = 0;

        // 第 iw 频只有前 in_eigv->n 个根，对应原 mode 数组下标 0 .. n-1
        // idxs_modes 随原数组递增，一旦越界则后续阶在该频均不存在
        for(size_t i = 0; i < eigfnmet->nmode; ++i){
            size_t idx = idxs_modes[i];
            if(idx >= in_eigv->n) break;

            eigvtmp->c_roots[eigvtmp->n] = in_eigv->c_roots[idx];
            eigvtmp->u_roots[eigvtmp->n] = in_eigv->u_roots ? in_eigv->u_roots[idx] : 0.0;
            if(eigvtmp->c_roots_iref != NULL){
                eigvtmp->c_roots_iref[eigvtmp->n] = in_eigv->c_roots_iref[idx];
            }

            eigvtmp->n++;
        }
        eigvtmp->c_roots = GRT_SAFE_REALLOC(eigvtmp->c_roots, sizeof(real_t)*eigvtmp->n);
        eigvtmp->u_roots  = GRT_SAFE_REALLOC(eigvtmp->u_roots, sizeof(real_t)*eigvtmp->n);
        if(eigvtmp->c_roots_iref != NULL){
            eigvtmp->c_roots_iref = GRT_SAFE_REALLOC(eigvtmp->c_roots_iref, sizeof(size_t)*eigvtmp->n);
        }

        eigfnmet->nf++;
    }
    eigfnmet->freqs = GRT_SAFE_REALLOC(eigfnmet->freqs, sizeof(real_t)*eigfnmet->nf);

    GRT_SAFE_FREE_PTR(idxs_modes);
}
