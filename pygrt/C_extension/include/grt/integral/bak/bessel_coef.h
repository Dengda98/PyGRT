/**
 * @file   bessel_coef.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-22
 *
 * 离散波数积分、Filon 积分和半解析校正使用的 Bessel 系数
 */

#pragma once

#include "grt/integral/k_integ.h"

/**
 * 计算各阶 Bessel 系数
 *
 * @param[in]   k          波数
 * @param[in]   r          震中距
 * @param[in]   calc_uir   是否同时计算径向导数
 * @param[out]  coef       Bessel 系数
 */
void grt_bessel_coef(real_t k, real_t r, bool calc_uir, GRT_BESSEL_COEF *coef);

/**
 * 同时计算 Bessel 系数及其波数导数，测度 k 的导数由调用方计入核函数
 *
 * @param[in]   k         正波数
 * @param[in]   r         震中距
 * @param[in]   calc_uir  是否同时计算径向导数对 k 的偏导
 * @param[out]  coef      含径向导数的 Bessel 系数
 * @param[out]  deriv     Bessel 系数对 k 的偏导
 */
void grt_bessel_coef_dk(real_t k, real_t r, bool calc_uir, GRT_BESSEL_COEF *coef, GRT_BESSEL_COEF *deriv);

/**
 * 合并 FIM 的余弦项和端点正弦项，计算带权的 Bessel 渐近系数
 *
 * @param[in]   k         波数
 * @param[in]   r         非零震中距
 * @param[in]   wc        余弦项权重
 * @param[in]   ws        正弦项权重
 * @param[in]   calc_uir  是否计算径向导数
 * @param[out]  coef      带权的 Bessel 渐近系数
 */
void grt_filon_coef(real_t k, real_t r, real_t wc, real_t ws, bool calc_uir, GRT_BESSEL_COEF *coef);

/**
 * 计算 exp(-h*k) k^p J_m(kr) 在正半轴上的积分及对应的近场项，结果已除以 dk
 * 普通项和近场项计算 p = 0 到 4，径向导数计算 p = 0 到 3
 *
 * @param[in]   h     路径垂向总长度
 * @param[in]   r     震中距，与 h 不能同时为零
 * @param[in]   dk    积分外部统一乘入的波数步长
 * @param[out]  coef  各次幂对应的 Bessel 积分系数
 */
void grt_bessel_moments(real_t h, real_t r, real_t dk, GRT_BESSEL_COEF coef[5]);

/**
 * 用同一组 Bessel 系数累加当前波数下的位移和空间导数
 *
 * @param[in,out]  K     积分状态
 * @param[in]      ir    震中距下标
 * @param[in]      coef  DWM 或 FIM 的 Bessel 系数
 * @param[in]      w     积分权重
 */
static inline void grt_accumulate_kernel(K_INTEG *K, size_t ir, const GRT_BESSEL_COEF *coef, real_t w)
{
    grt_accumulate_term(coef, K->QWV, false, w, K->sumJ[ir]);
    if(K->calc_upar){
        grt_accumulate_term(coef, K->QWVz, false, w, K->sumJz[ir]);
        grt_accumulate_term(coef, K->QWV,  true,  w, K->sumJr[ir]);
    }
}
