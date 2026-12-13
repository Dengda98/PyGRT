/**
 * @file   source.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 以下代码实现的是 震源系数————爆炸源，垂直力源，水平力源，剪切源， 参考：
 *             1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.  
 *
 */


#include <stdio.h>
#include <complex.h>
#include <string.h>

#include "grt/dynamic/source.h"


void grt_source_coef(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    // 先全部赋0 
    memset(src_coefD, 0, sizeof(cplxChnlGrid));
    memset(src_coefU, 0, sizeof(cplxChnlGrid));

    grt_source_coef_PSV(mstat, src_coefD, src_coefU);
    grt_source_coef_SH(mstat, src_coefD, src_coefU);
}


void grt_source_coef_PSV(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    size_t isrc = mstat->mod1d->isrc;
    cplx_t eta = mstat->eta[isrc];
    cplx_t etb = mstat->etb[isrc];
    cplx_t sa2 = mstat->sa2[isrc];
    cplx_t sb2 = mstat->sb2[isrc];
    cplx_t omega = mstat->omega;
    cplx_t k = mstat->k;
    cplx_t p = mstat->p;
    cplx_t p2 = mstat->p2;
    cplx_t tmp;

    // 用 p, eta 和 etb 表示震源系数，避免垂直入射时除以 k
    src_coefD[0][0] = tmp = omega*sa2/eta;                  src_coefU[0][0] = tmp;
    src_coefD[1][0] = tmp = -1.0;                           src_coefU[1][0] = -tmp;
    src_coefD[2][0] = tmp = -p/eta;                         src_coefU[2][0] = tmp;
    src_coefD[3][0] = tmp = omega*(2.0*sa2 - 3.0*p2)/eta;   src_coefU[3][0] = tmp;
    src_coefD[4][0] = tmp = 2.0*k;                          src_coefU[4][0] = -tmp;
    src_coefD[5][0] = tmp = -k*p/eta;                       src_coefU[5][0] = tmp;

    if(!mstat->mod1d->isLiquid[isrc]){
        src_coefD[1][1] = tmp = -p/etb;                         src_coefU[1][1] = tmp;
        src_coefD[2][1] = tmp = -1.0;                           src_coefU[2][1] = -tmp;
        src_coefD[3][1] = tmp = -3.0*k;                         src_coefU[3][1] = -tmp;
        src_coefD[4][1] = tmp = omega*(2.0*p2 - sb2)/etb;       src_coefU[4][1] = tmp;
        src_coefD[5][1] = tmp = -k;                             src_coefU[5][1] = -tmp;
    }
}


void grt_source_coef_SH(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    size_t isrc = mstat->mod1d->isrc;
    if(mstat->mod1d->isLiquid[isrc]){
        return;
    }

    // 全波 SH 振幅吸收接收矩阵中的 k，反射透射系数不变
    cplx_t hf = mstat->omega * mstat->sb2[isrc] / mstat->etb[isrc];
    cplx_t ds = -GRT_SQUARE(mstat->omega) * mstat->sb2[isrc];
    src_coefD[2][2] = src_coefU[2][2] = hf;
    src_coefD[4][2] = ds;
    src_coefU[4][2] = -ds;
    src_coefD[5][2] = src_coefU[5][2] = mstat->k * hf;
}
