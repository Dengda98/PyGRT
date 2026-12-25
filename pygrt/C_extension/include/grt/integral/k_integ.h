/**
 * @file   k_integ.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-04-03
 * 
 *     波数积分的公共状态和积分项组装
 *                   
 */

#pragma once 

#include <stdbool.h>

#include "grt/common/const.h"

/** 各震中距的波数积分结果 */
typedef struct K_INTEG {
    bool calc_upar;         ///< 是否计算空间导数
    cplxIntegGrid *sumJ;    ///< 积分值
    cplxIntegGrid *sumJz;   ///< z偏导的积分值
    cplxIntegGrid *sumJr;   ///< r偏导的积分值
} K_INTEG;

/**
 * 初始化 K_INTEG
 * 
 * @param[in]    calc_upar     是否计算空间导数，这将决定是否申请对应变量的内存
 * @param[in]    nr            震中距个数
 * 
 * @return      K_INTEG 结构体指针
 */
K_INTEG * grt_init_K_INTEG(const bool calc_upar, const size_t nr);

/**
 * 释放 K_INTEG 指针内存
 * 
 * @param[in,out]   K     K_INTEG 结构体指针
 */
void grt_free_K_INTEG(K_INTEG *K);

/**
 * 按公式 (5.6.22) 组装一个震源的四个积分项，数值积分与解析校正共用
 *
 * @param[in]   m       Bessel 函数阶数
 * @param[in]   J       普通项系数
 * @param[in]   near_J  近场项系数
 * @param[in]   qwv     当前震源的核函数
 * @param[out]  row     四个积分项
 */
static inline void grt_int_Pk_row(
    int m, const real_t *J, const real_t *near_J, const cplx_t qwv[GRT_CHANNEL_NUM], cplx_t row[GRT_INTEG_NUM])
{
    row[2] = qwv[1] * J[m];
    if(m == 0){
        row[0] = -qwv[0] * J[1];
        row[1] = row[3] = 0.0;
    } else {
        row[0] =   qwv[0] * J[m-1];
        row[1] = - m * (qwv[0] + qwv[2]) * near_J[m];
        row[3] = - qwv[2] * J[m-1];
    }
}

/**
 * 按公式 (5.6.22) 将各积分项合并为三个分量
 * 
 * @param[in]     sumJ            积分结果
 * @param[out]    tol             Z、R、T分量结果
 */
void grt_merge_Pk(const cplxIntegGrid sumJ, cplxChnlGrid tol);
