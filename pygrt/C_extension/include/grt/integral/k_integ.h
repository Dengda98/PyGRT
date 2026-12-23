/**
 * @file   k_integ.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-04-03
 * 
 *     波数积分的公共状态、Bessel 系数和积分项组装
 *                   
 */

#pragma once 

#include <stdbool.h>

#include "grt/common/const.h"

typedef struct K_INTEG {
    bool calc_upar;         ///< 是否计算空间导数

    cplxChnlGrid QWV;       ///< 当前波数的位移核
    cplxChnlGrid QWVz;      ///< 当前波数的深度导数核

    cplxIntegGrid SUM;      ///< 被积函数，用于临时存储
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
 * 复制 K_INTEG 
 * 
 * @param[in]   K     源 K_INTEG 结构体指针
 * @param[in]   nr    源积分数组的震中距个数
 * @return      复制的K_INTEG 结构体指针
 */
K_INTEG * grt_copy_K_INTEG(const K_INTEG *K, size_t nr);

/**
 * 释放 K_INTEG 指针内存
 * 
 * @param[in,out]   K     K_INTEG 结构体指针
 */
void grt_free_K_INTEG(K_INTEG *K);

/** Bessel 系数，单力源已在震源系数中计入测度 k */
typedef struct {
    real_t moment_scale;               ///< 数值积分时矩源乘 k，解析积分时取 1
    real_t J[GRT_MORDER_MAX+1];        ///< Jm(kr)
    real_t near_J[GRT_MORDER_MAX+1];   ///< Jm(kr)/(kr)，仅用于 m > 0
    real_t Jr[GRT_MORDER_MAX+1];       ///< J 的径向导数
    real_t near_Jr[GRT_MORDER_MAX+1];  ///< near_J 的径向导数
} GRT_BESSEL_COEF;

/**
 * 按公式 (5.6.22) 组装一个震源的四个积分项，数值积分与解析校正共用
 *
 * @param[in]   m       Bessel 函数阶数
 * @param[in]   J       普通项系数
 * @param[in]   near_J  近场项系数
 * @param[in]   qwv     当前震源的核函数
 * @param[in]   scale   公共比例因子
 * @param[out]  row     四个积分项
 */
static inline void grt_int_Pk_row(
    int m, const real_t *J, const real_t *near_J, const cplx_t qwv[GRT_CHANNEL_NUM], real_t scale, cplx_t row[GRT_INTEG_NUM])
{
    row[2] = qwv[1] * (scale*J[m]);
    if(m == 0){
        row[0] = -qwv[0] * (scale*J[1]);
        row[1] = row[3] = 0.0;
    } else {
        row[0] =   qwv[0] * (scale*J[m-1]);
        row[1] = - m * (qwv[0] + qwv[2]) * (scale*near_J[m]);
        row[3] = - qwv[2] * (scale*J[m-1]);
    }
}

/**
 * 使用已有的 Bessel 系数组装被积函数
 *
 * @param[in]   coef       Bessel 系数
 * @param[in]   QWV        核函数或其深度导数
 * @param[in]   calc_uir   是否使用径向导数
 * @param[out]  SUM        各阶被积函数
 */
void grt_int_Pk_coef(const GRT_BESSEL_COEF *coef, const cplxChnlGrid QWV, bool calc_uir, cplxIntegGrid SUM);

/**
 * 将已组装的各积分项按权重累加
 *
 * @param[in]      term  当前采样点或区间的各积分项
 * @param[in]      w     积分权重
 * @param[in,out]  sumJ  当前震中距的积分结果
 */
static inline void grt_accumulate_grid(const cplxIntegGrid term, real_t w, cplxIntegGrid sumJ)
{
    GRT_LOOP_IntegGrid(im, v){
        sumJ[im][v] += w * term[im][v];
    }
}

/**
 * 按给定的 Bessel 系数和权重累加位移或空间导数
 *
 * @param[in]      coef      Bessel 系数
 * @param[in]      QWV       位移核或深度导数核
 * @param[in]      radial    是否计算径向导数
 * @param[in]      w         积分权重
 * @param[in,out]  sumJ      当前震中距的积分结果
 */
static inline void grt_accumulate_term(const GRT_BESSEL_COEF *coef, const cplxChnlGrid QWV, bool radial, real_t w, cplxIntegGrid sumJ)
{
    cplxIntegGrid term;
    grt_int_Pk_coef(coef, QWV, radial, term);
    grt_accumulate_grid(term, w, sumJ);
}

/**
 * 按公式 (5.6.22) 将各积分项合并为三个分量
 * 
 * @param[in]     sumJ            积分结果
 * @param[out]    tol             Z、R、T分量结果
 */
void grt_merge_Pk(const cplxIntegGrid sumJ, cplxChnlGrid tol);
