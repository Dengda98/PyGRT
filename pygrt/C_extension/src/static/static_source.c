/**
 * @file   static_source.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-02-18
 * 
 * 静态震源系数，包括爆炸源、垂直力源、水平力源和剪切源，参考：
 *             1. 谢小碧, 姚振兴, 1989. 计算分层介质中位错点源静态位移场的广义反射、
 *                透射系数矩阵和离散波数方法[J]. 地球物理学报(3): 270-280.
 *
 */


#include <string.h>

#include "grt/static/static_source.h"

void grt_static_source_coef(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    memset(src_coefD, 0, sizeof(cplxChnlGrid));
    memset(src_coefU, 0, sizeof(cplxChnlGrid));

    grt_static_source_coef_PSV(mstat, src_coefD, src_coefU);
    grt_static_source_coef_SH(mstat, src_coefD, src_coefU);
}


void grt_static_source_coef_PSV(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    size_t isrc = mstat->mod1d->isrc;
    cplx_t tmp;

    if(mstat->mod1d->isLiquid[isrc]){
        // 液体以 k 乘位移势为振幅，爆炸源提出 -omega^2/Vp^2
        // VF 和 HF 的原始系数正比于 k，并入波数积分测度后正比于 k^2
        real_t k = creal(mstat->k);

        // 爆炸源 EX
        src_coefD[0][0] = tmp = -1.0;                    src_coefU[0][0] = tmp;

        // 垂直力源 VF
        src_coefD[1][0] = tmp = -k*k;                    src_coefU[1][0] = -tmp;

        // 水平力源 HF
        src_coefD[2][0] = tmp = -k*k;                    src_coefU[2][0] = tmp;

        // 剪切位错 DD, m=0
        src_coefD[3][0] = tmp = -3.0*k*k;                src_coefU[3][0] = tmp;

        // 剪切位错 DS, m=1
        src_coefD[4][0] = tmp = 2.0*k*k;                 src_coefU[4][0] = -tmp;

        // 剪切位错 SS, m=2
        src_coefD[5][0] = tmp = -k*k;                    src_coefU[5][0] = tmp;
        return;
    }

    cplx_t delta = mstat->layers[isrc].delta;
    cplx_t A = 1.0 + delta;

    // 固体中 VF 和 HF 的 1/k 与波数积分测度 k 直接约去，k=0 时也可计算

    // 爆炸源 EX
    src_coefD[0][0] = tmp = (delta-1.0)/A;               src_coefU[0][0] = tmp;

    // 垂直力源 VF
    src_coefD[1][0] = tmp = -1.0/(2.0*A);                src_coefU[1][0] = -tmp;
    src_coefD[1][1] = tmp = -1.0/(2.0*A);                src_coefU[1][1] = -tmp;

    // 水平力源 HF
    src_coefD[2][0] = tmp = 1.0/(2.0*A);                 src_coefU[2][0] = tmp;
    src_coefD[2][1] = tmp = -1.0/(2.0*A);                src_coefU[2][1] = tmp;

    // 剪切位错 DD, m=0
    src_coefD[3][0] = tmp = (-1.0+4.0*delta)/(2.0*A);    src_coefU[3][0] = tmp;
    src_coefD[3][1] = tmp = -3.0/(2.0*A);                src_coefU[3][1] = tmp;

    // 剪切位错 DS, m=1
    src_coefD[4][0] = tmp = -delta/A;                    src_coefU[4][0] = -tmp;
    src_coefD[4][1] = tmp = 1.0/A;                       src_coefU[4][1] = -tmp;

    // 剪切位错 SS, m=2
    src_coefD[5][0] = tmp = 1.0/(2.0*A);                 src_coefU[5][0] = tmp;
    src_coefD[5][1] = tmp = -1.0/(2.0*A);                src_coefU[5][1] = tmp;
}


void grt_static_source_coef_SH(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    if(mstat->mod1d->isLiquid[mstat->mod1d->isrc]){
        return;
    }

    // HF 的 -1/k 已并入波数积分测度 k
    cplx_t tmp;

    // 水平力源 HF
    src_coefD[2][2] = tmp = -1.0;                        src_coefU[2][2] = tmp;

    // 剪切位错 DS, m=1
    src_coefD[4][2] = tmp = 1.0;                         src_coefU[4][2] = -tmp;

    // 剪切位错 SS, m=2
    src_coefD[5][2] = tmp = -1.0;                        src_coefU[5][2] = tmp;
}
