/**
 * @file   source0.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 *
 * 以下代码实现的是 震源系数————爆炸源，垂直力源，水平力源，剪切源， 参考：
 *             1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.
 *
 */


#include <string.h>

#include "grt/dynamic/source.h"

void grt_source_coef(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    memset(src_coefD, 0, sizeof(cplxChnlGrid));
    memset(src_coefU, 0, sizeof(cplxChnlGrid));

    grt_source_coef_PSV(mstat, src_coefD, src_coefU);
    grt_source_coef_SH(mstat, src_coefD, src_coefU);
}


void grt_source_coef_PSV(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    size_t isrc = mstat->mod1d->isrc;
    cplx_t eta = mstat->layers[isrc].eta;
    cplx_t etb = mstat->layers[isrc].etb;
    cplx_t sa2 = mstat->layers[isrc].sa2;
    cplx_t sb2 = mstat->layers[isrc].sb2;
    cplx_t omega = mstat->omega;
    cplx_t k = mstat->k;
    cplx_t p = mstat->p;
    cplx_t p2 = mstat->p2;
    cplx_t tmp;

    // 用 p, eta 和 etb 表示震源系数，避免垂直入射时除以 k

    // 爆炸源 EX
    src_coefD[0][0] = tmp = omega*sa2/eta;                   src_coefU[0][0] = tmp;

    // 垂直力源 VF， 已并入波数积分测度 k
    src_coefD[1][0] = tmp = -k;                              src_coefU[1][0] = -tmp;

    // 水平力源 HF， 已并入波数积分测度 k
    src_coefD[2][0] = tmp = -k*p/eta;                        src_coefU[2][0] = tmp;

    // 剪切位错 DD, m=0
    src_coefD[3][0] = tmp = omega*(2.0*sa2 - 3.0*p2)/eta;    src_coefU[3][0] = tmp;

    // 剪切位错 DS, m=1
    src_coefD[4][0] = tmp = 2.0*k;                           src_coefU[4][0] = -tmp;

    // 剪切位错 SS, m=2
    src_coefD[5][0] = tmp = -k*p/eta;                        src_coefU[5][0] = tmp;

    if(!mstat->mod1d->isLiquid[isrc]){
        // 垂直力源 VF， 已并入波数积分测度 k
        src_coefD[1][1] = tmp = -k*p/etb;                    src_coefU[1][1] = tmp;

        // 水平力源 HF， 已并入波数积分测度 k
        src_coefD[2][1] = tmp = -k;                          src_coefU[2][1] = -tmp;

        // 剪切位错 DD, m=0
        src_coefD[3][1] = tmp = -3.0*k;                      src_coefU[3][1] = -tmp;

        // 剪切位错 DS, m=1
        src_coefD[4][1] = tmp = omega*(2.0*p2 - sb2)/etb;    src_coefU[4][1] = tmp;

        // 剪切位错 SS, m=2
        src_coefD[5][1] = tmp = -k;                          src_coefU[5][1] = -tmp;
    }
}


void grt_source_coef_SH(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    size_t isrc = mstat->mod1d->isrc;
    if(mstat->mod1d->isLiquid[isrc]){
        return;
    }

    cplx_t etb = mstat->layers[isrc].etb;
    cplx_t sb2 = mstat->layers[isrc].sb2;
    cplx_t omega = mstat->omega;
    cplx_t k = mstat->k;
    cplx_t tmp;

    // 水平力源 HF， 已并入波数积分测度 k
    src_coefD[2][2] = tmp = k*omega*sb2/etb;                 src_coefU[2][2] = tmp;

    // 剪切位错 DS, m=1
    src_coefD[4][2] = tmp = -GRT_SQUARE(omega)*sb2;          src_coefU[4][2] = -tmp;

    // 剪切位错 SS, m=2
    src_coefD[5][2] = tmp = k*omega*sb2/etb;                 src_coefU[5][2] = tmp;
}


void grt_source_coef_k0(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    grt_source_coef(mstat, src_coefD, src_coefU);

    // 垂直入射时 VF 只激发 P 波，HF 只激发 SV 和 SH 波
    size_t isrc = mstat->mod1d->isrc;
    src_coefD[GRT_SRC_M_VF_INDEX][0] = -1.0;
    src_coefU[GRT_SRC_M_VF_INDEX][0] =  1.0;
    if(!mstat->mod1d->isLiquid[isrc]){
        src_coefD[GRT_SRC_M_HF_INDEX][1] = -1.0;
        src_coefU[GRT_SRC_M_HF_INDEX][1] =  1.0;
        src_coefD[GRT_SRC_M_HF_INDEX][2] = src_coefU[GRT_SRC_M_HF_INDEX][2] = mstat->omega * mstat->layers[isrc].sb2 / mstat->layers[isrc].etb;
    }
}
