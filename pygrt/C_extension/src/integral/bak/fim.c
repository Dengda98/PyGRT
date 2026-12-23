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

#include "grt/integral/bak/bessel_coef.h"
#include "grt/integral/bak/fim.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/bak/converg/converg.h"
#include "grt/integral/iostats.h"
#include "grt/common/const.h"
#include "grt/common/model.h"


void grt_int_Pk_filon(real_t k, real_t r, bool iscos, const cplxChnlGrid QWV, bool calc_uir, cplxIntegGrid SUM)
{
    GRT_BESSEL_COEF coef;
    grt_filon_coef(k, r, iscos, !iscos, calc_uir, &coef);
    grt_int_Pk_coef(&coef, QWV, calc_uir, SUM);
}


/**
 * 将端点权重并入渐近系数，累加当前波数的位移和空间导数
 *
 * @param[in,out]  K     积分状态
 * @param[in]      ir    震中距下标
 * @param[in]      r     震中距
 * @param[in]      k     当前波数
 * @param[in]      edge  左端点为 1，右端点为 -1，内部点为 0
 * @param[in]      wc    余弦项权重
 * @param[in]      ws    正弦项权重
 */
static inline void accumulate_fim(K_INTEG *K, size_t ir, real_t r, real_t k, int edge, real_t wc, real_t ws)
{
    GRT_BESSEL_COEF coef;
    real_t c = edge ? 0.5*wc : wc;
    grt_filon_coef(k, r, c, edge*ws, K->calc_upar, &coef);
    grt_accumulate_kernel(K, ir, &coef, 1.0);
}


real_t grt_linear_filon_integ(
    MODEL1D_STATE *mstat, real_t k0, real_t dk0, real_t dk, real_t kmax,
    size_t nr, const real_t *rs, const GRT_CONVERG_METHODS *converg, K_INTEG *K, FILE *fstats[2], GRT_KernelFunc kerfunc)
{   
    if(kmax <= k0){
        return k0;
    }
    size_t n = round((kmax - k0) / dk);

    real_t k = k0;
    real_t *wc = GRT_SAFE_MALLOC(nr * sizeof(*wc));
    real_t *ws = GRT_SAFE_MALLOC(nr * sizeof(*ws));
    for(size_t ir = 0; ir < nr; ++ir){
        real_t x = dk*rs[ir];
        real_t scale = sqrt(2.0/(PI*rs[ir])) / dk0;
        wc[ir] = scale * dk * GRT_SQUARE(sin(0.5*x) / (0.5*x));
        ws[ir] = scale * (sin(x)/x - 1.0) / rs[ir];
    }

    for(size_t ik = 0; ik <= n; ++ik){
        int edge = (ik == 0) - (ik == n);
        k = (ik == n) ? kmax : k0 + ik*dk;

        // 左端点已由 DWM 记录，统计文件只写入后续采样点
        bool write_stats = (ik > 0) && (fstats != NULL);
        kerfunc(mstat, k, K->QWV, K->calc_upar, K->QWVz);
        if(write_stats && fstats[0] != NULL){
            grt_write_stats(fstats[0], k, K->calc_upar ? K->QWVz : K->QWV);
        }
        grt_converg_modify_kernel(converg, GRT_CONVERG_MASK_MODIFY_KERNEL, k, K->QWV, K->calc_upar, K->QWVz);
        if(write_stats && fstats[1] != NULL){
            grt_write_stats(fstats[1], k, K->calc_upar ? K->QWVz : K->QWV);
        }

        for(size_t ir = 0; ir < nr; ++ir){
            accumulate_fim(K, ir, rs[ir], k, edge, wc[ir], ws[ir]);
        }
    }

    GRT_SAFE_FREE_PTR(wc);
    GRT_SAFE_FREE_PTR(ws);

    return k;
}

