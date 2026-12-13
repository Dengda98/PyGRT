/**
 * @file   fim.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 以下代码实现的是基于线性插值的Filon积分，参考：
 * 
 *         1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.  
 *         2. 纪晨, 姚振兴. 1995. 区域地震范围的宽频带理论地震图算法研究. 地球物理学报. 38(4)
 * 
 */

#include <stdio.h> 
#include <complex.h>
#include <stdlib.h>
#include <string.h>

#include "grt/integral/fim.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/iostats.h"
#include "grt/common/const.h"
#include "grt/common/model.h"



// 余弦项在端点取半权，正弦余项在左右端点符号相反
static void accumulate_filon(
    real_t k, real_t r, const cplxChnlGrid QWV, bool calc_uir, int edge, real_t wc, real_t ws,
    cplxIntegGrid sample, cplxIntegGrid sum, cplxIntegGrid result, real_t dk0)
{
    GRT_LOOP_IntegGrid(im, v){
        sum[im][v] += sample[im][v];
    }
    if(edge != 0){
        real_t scale = sqrt(2.0/(PI*r)) / dk0;
        cplxIntegGrid sine = {0};
        grt_int_Pk_filon(k, r, false, QWV, calc_uir, sine);
        GRT_LOOP_IntegGrid(im, v){
            result[im][v] += scale * (edge * ws * sine[im][v] - 0.5 * wc * sample[im][v]);
            if(edge < 0){
                result[im][v] += scale * wc * sum[im][v];
            }
        }
    }
}


real_t grt_linear_filon_integ(
    MODEL1D_STATE *mstat, real_t k0, real_t dk0, real_t dk, real_t kmax, real_t keps,
    size_t nr, real_t *rs, K_INTEG *K, FILE *fstats[2], GRT_KernelFunc kerfunc)
{   
    if(kmax <= k0){
        return k0;
    }
    size_t n = ceil((kmax - k0) / dk);

    // 单独累加 Filon 段的余弦项
    K_INTEG *K2 = grt_init_K_INTEG(K->calc_upar, nr);

    real_t k = k0;
    bool *done = GRT_SAFE_CALLOC(nr, sizeof(bool));
    real_t *wc = GRT_SAFE_CALLOC(nr, sizeof(real_t));
    real_t *ws = GRT_SAFE_CALLOC(nr, sizeof(real_t));
    for(size_t ir = 0; ir < nr; ++ir){
        real_t x = dk*rs[ir];
        wc[ir] = dk * GRT_SQUARE(sin(0.5*x) / (0.5*x));
        ws[ir] = (sin(x)/x - 1.0) / rs[ir];
    }

    for(size_t ik = 0; ik <= n; ++ik){
        k = k0 + ik*dk;
        // 左端点沿用 DWM 末点，采样点与 DCM 参考波数重合时复用参考核
        if(ik > 0){
            if(K->applyDCM && (k == K->kmax)){
                memcpy(K->QWV, K->QWV_kmax, sizeof(cplxChnlGrid));
                if(K->calc_upar){
                    memcpy(K->QWVz, K->QWVz_kmax, sizeof(cplxChnlGrid));
                }
            } else {
                kerfunc(mstat, k, K->QWV, K->calc_upar, K->QWVz);
                if(mstat->stats == GRT_INVERSE_FAILURE){
                    goto BEFORE_RETURN;
                }
            }
            if(fstats != NULL && fstats[0] != NULL){
                grt_write_stats(fstats[0], k, K->calc_upar ? K->QWVz : K->QWV);
            }
            if(K->applyDCM){
                grt_int_dcm_revision(K->kmax, k, K->QWV, K->QWV_kmax, K->calc_upar, K->QWVz, K->QWVz_kmax);
            }
            if(fstats != NULL && fstats[1] != NULL){
                grt_write_stats(fstats[1], k, K->calc_upar ? K->QWVz : K->QWV);
            }
        }

        bool all_done = true;
        for(size_t ir = 0; ir < nr; ++ir){
            if(done[ir]){
                continue;
            }
            real_t r = rs[ir];
            grt_int_Pk_filon(k, r, true, K->QWV, false, K2->SUM);
            done[ir] = (ik == n) || ((ik > 0) && (keps > 0.0) && grt_integ_converged(K2->SUM, K2->sumJ[ir], keps));
            all_done = all_done && done[ir];

            // 左右端点的正弦余项符号相反
            int edge = 0;
            if(ik == 0){
                edge = 1;
            } else if(done[ir]){
                edge = -1;
            }
            accumulate_filon(k, r, K->QWV, false, edge, wc[ir], ws[ir], K2->SUM, K2->sumJ[ir], K->sumJ[ir], dk0);
            if(K->calc_upar){
                grt_int_Pk_filon(k, r, true, K->QWVz, false, K2->SUM);
                accumulate_filon(k, r, K->QWVz, false, edge, wc[ir], ws[ir], K2->SUM, K2->sumJz[ir], K->sumJz[ir], dk0);
                grt_int_Pk_filon(k, r, true, K->QWV, true, K2->SUM);
                accumulate_filon(k, r, K->QWV, true, edge, wc[ir], ws[ir], K2->SUM, K2->sumJr[ir], K->sumJr[ir], dk0);
            }
        }
        if(all_done){
            break;
        }
    }

    BEFORE_RETURN:
    grt_free_K_INTEG(K2);

    GRT_SAFE_FREE_PTR(done);
    GRT_SAFE_FREE_PTR(wc);
    GRT_SAFE_FREE_PTR(ws);

    return k;
}

