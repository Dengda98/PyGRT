/**
 * @file   static_source.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-02-18
 * 
 * 以下代码实现的是 静态震源系数————剪切源， 参考：
 *             1. 谢小碧, 姚振兴, 1989. 计算分层介质中位错点源静态位移场的广义反射、
 *                透射系数矩阵和离散波数方法[J]. 地球物理学报(3): 270-280.
 *
 */


#include <stdio.h>
#include <complex.h>
#include <string.h>

#include "grt/static/static_source.h"


inline GCC_ALWAYS_INLINE void _source_PSV(const cplx_t delta, const real_t k, cplxChnlGrid coefD, cplxChnlGrid coefU)
{
    cplx_t tmp;
    cplx_t A = 1.0+delta;

    // 爆炸源
    coefD[0][0] = tmp = (delta-1.0)/A;         coefU[0][0] = tmp;    

    // 垂直力源
    coefD[1][0] = tmp = -1.0/(2.0*A*k);        coefU[1][0] = - tmp;   
    coefD[1][1] = tmp;                         coefU[1][1] = - tmp;

    // 水平力源
    coefD[2][0] = tmp = 1.0/(2.0*A*k);          coefU[2][0] = tmp;   
    coefD[2][1] = - tmp;                        coefU[2][1] = - tmp;

    // 剪切位错
    // m=0
    coefD[3][0] = tmp = (-1.0+4.0*delta)/(2.0*A);    coefU[3][0] = tmp;
    coefD[3][1] = tmp = -3.0/(2.0*A);                coefU[3][1] = tmp;
    // m=1
    coefD[4][0] = tmp = -delta/A;                       coefU[4][0] = - tmp;
    coefD[4][1] = tmp = 1.0/A;                          coefU[4][1] = - tmp;
    // m=2
    coefD[5][0] = tmp = 1.0/(2.0*A);                   coefU[5][0] = tmp;
    coefD[5][1] = tmp = -1.0/(2.0*A);                  coefU[5][1] = tmp;
}


inline GCC_ALWAYS_INLINE void _source_SH(const real_t k, cplxChnlGrid coefD, cplxChnlGrid coefU)
{
    cplx_t tmp;

    // 水平力源
    coefD[2][2] = tmp = - 1.0/k;                 coefU[2][2] = tmp;

    // 剪切位错
    // m=1
    coefD[4][2] = tmp = 1.0;                     coefU[4][2] = - tmp;
    // m=2
    coefD[5][2] = tmp = - 1.0;                   coefU[5][2] = tmp;
}


void grt_static_source_coef(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    // 先全部赋0 
    memset(src_coefD, 0, sizeof(cplxChnlGrid));
    memset(src_coefU, 0, sizeof(cplxChnlGrid));
    
    grt_static_source_coef_PSV(mstat, src_coefD, src_coefU);
    grt_static_source_coef_SH(mstat, src_coefD, src_coefU);
}


void grt_static_source_coef_PSV(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    size_t isrc = mstat->mod1d->isrc;
    cplx_t delta = mstat->delta[isrc];
    real_t k = creal(mstat->k);

    if(mstat->mod1d->isLiquid[isrc]){
        // 液体以 k 乘位移势为振幅，爆炸源提出 -omega^2/Vp^2，其余取原始动态核的零频极限
        src_coefD[0][0] = -1.0;       src_coefU[0][0] = -1.0;
        src_coefD[1][0] = -k;         src_coefU[1][0] =  k;
        src_coefD[2][0] = -k;         src_coefU[2][0] = -k;
        src_coefD[3][0] = -3.0*k*k;  src_coefU[3][0] = -3.0*k*k;
        src_coefD[4][0] =  2.0*k*k;  src_coefU[4][0] = -2.0*k*k;
        src_coefD[5][0] = -k*k;       src_coefU[5][0] = -k*k;
        return;
    }
    _source_PSV(delta, k, src_coefD, src_coefU);
}


void grt_static_source_coef_SH(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    if(mstat->mod1d->isLiquid[mstat->mod1d->isrc]){
        return;
    }
    real_t k = creal(mstat->k);
    
    _source_SH(k, src_coefD, src_coefU);
}
