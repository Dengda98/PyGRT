/**
 * @file   dcm.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 *
 * 自适应波数积分的 DCM 尾项拟合与校正
 */

#pragma once

#include "grt/integral/k_integ.h"
#include "grt/integral/kernel.h"

#define GRT_DCM_EXTRA_SAMPLES  6  ///< 截止点外的拟合样点数

/**
 * 源检等深时，从样点扣除截止点的位移核，深度导数核按 k/K 缩放后扣除
 *
 * @param[in]      cutoff     截止波数 K 处的原始核
 * @param[in,out]  sample     波数 k 处的核，返回扣除后的余核
 * @param[in]      calc_upar  是否计算空间导数
 */
void grt_dcm_subtract_cutoff(const GRT_KERNEL_SAMPLE *cutoff, GRT_KERNEL_SAMPLE *sample, bool calc_upar);

/**
 * 用截止波数 K 及其后的原始样点分别拟合位移核 F 和深度导数核 F_z/k
 * 记补采宽度为 L，两者的拟合形式均为
 *     exp(-(k-K)*d) * (c0 + c1*(k-K)/L + c2*((K/k)^2-1))
 *
 * 非等深时，补回各项从 K 到无穷的积分
 * 等深时，有限区间应已调用 grt_dcm_subtract_cutoff 扣除常数项，
 * 故常数项从零开始补回，逆平方项从 K 开始补回，一次项取零
 *
 * @param[in]      nr       震中距个数
 * @param[in]      rs       震中距数组
 * @param[in]      d        深度差的绝对值，等深容差内取零
 * @param[in]      samples  截止点及其后按步长逐次加倍取得的原始样点
 * @param[in,out]  K        已含有限区间积分的结果
 */
void grt_dcm_correct_tail(size_t nr, const real_t *rs, real_t d, const GRT_KERNEL_SAMPLE samples[GRT_DCM_EXTRA_SAMPLES+1], K_INTEG *K);
