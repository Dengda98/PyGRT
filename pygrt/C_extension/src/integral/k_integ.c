/**
 * @file   k_integ.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-04-03
 * 
 *     波数积分的公共状态和积分项组装
 *                   
 */


#include <stdio.h>
#include <stdbool.h>
#include <stdlib.h>

#include "grt/common/const.h"
#include "grt/integral/k_integ.h"


K_INTEG * grt_init_K_INTEG(const bool calc_upar, const size_t nr)
{
    K_INTEG *K = GRT_SAFE_CALLOC(1, sizeof(K_INTEG));
    K->calc_upar = calc_upar;
    K->sumJ  = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
    K->sumJz = K->sumJr = NULL;
    if(calc_upar){
        K->sumJz = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
        K->sumJr = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
    }
    return K;
}

void grt_free_K_INTEG(K_INTEG *K)
{
    GRT_SAFE_FREE_PTR(K->sumJ);
    GRT_SAFE_FREE_PTR(K->sumJz);
    GRT_SAFE_FREE_PTR(K->sumJr);
    GRT_SAFE_FREE_PTR(K);
}

void grt_merge_Pk(const cplxIntegGrid sumJ, cplxChnlGrid tol)
{   
    for(int i=0; i<GRT_SRC_M_NUM; ++i){
        int modr = GRT_SRC_M_ORDERS[i];
        if(modr==0){
            tol[i][0] = sumJ[i][2];
            tol[i][1] = sumJ[i][0];
        }
        else {
            tol[i][0] = sumJ[i][2];
            tol[i][1] = sumJ[i][0] + sumJ[i][1];
            tol[i][2] = - sumJ[i][1] + sumJ[i][3];
        }
    }
}
