/**
 * @file   k_integ.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-04-03
 * 
 *     波数积分的公共状态、Bessel 系数和积分项组装
 *                   
 */


#include <stdio.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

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

K_INTEG * grt_copy_K_INTEG(const K_INTEG *K, size_t nr)
{
    K_INTEG *K0 = GRT_SAFE_CALLOC(1, sizeof(K_INTEG));
    // 先直接赋值，实现浅拷贝
    *K0 = *K;

    // 对指针部分再重新申请内存并赋值，实现深拷贝
    K0->sumJ  = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
    memcpy(K0->sumJ, K->sumJ, sizeof(cplxIntegGrid)*nr);
    K0->sumJz = K0->sumJr = NULL;
    if(K->calc_upar){
        K0->sumJz = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
        memcpy(K0->sumJz, K->sumJz, sizeof(cplxIntegGrid)*nr);
        K0->sumJr = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
        memcpy(K0->sumJr, K->sumJr, sizeof(cplxIntegGrid)*nr);
    }
    return K0;
}

void grt_free_K_INTEG(K_INTEG *K)
{
    GRT_SAFE_FREE_PTR(K->sumJ);
    GRT_SAFE_FREE_PTR(K->sumJz);
    GRT_SAFE_FREE_PTR(K->sumJr);
    GRT_SAFE_FREE_PTR(K);
}


void grt_int_Pk_coef(const GRT_BESSEL_COEF *coef, const cplxChnlGrid QWV, bool calc_uir, cplxIntegGrid SUM)
{
    const real_t *J = calc_uir ? coef->Jr : coef->J;
    const real_t *near_J = calc_uir ? coef->near_Jr : coef->near_J;
    for(int i = 0; i < GRT_SRC_M_NUM; ++i){
        real_t scale = GRT_SRC_M_INDEX_IS_FORCE(i) ? 1.0 : coef->moment_scale;
        grt_int_Pk_row(GRT_SRC_M_ORDERS[i], J, near_J, QWV[i], scale, SUM[i]);
    }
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
