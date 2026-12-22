/**
 * @file   grn.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 *
 * 通过自适应波数积分和 DCM 尾项校正计算动态格林函数频谱
 */

#pragma once

#include "grt/common/model.h"
#include "grt/dynamic/grnspec.h"

/**
 * 分频率计算动态格林函数频谱
 *
 * @param[in,out]  mod1d      插入虚拟层后的模型
 * @param[in,out]  grn        频率网格、震中距和各分量频谱
 * @param[in]      k0         零频上限系数
 * @param[in]      ampk       频率项放大系数
 * @param[in]      vmin       计算波数积分上限时采用的参考速度
 * @param[in]      tol        归一化插值残差容差
 * @param[in]      print_log  是否输出日志
 */
void grt_integ_grn_spec(MODEL1D *mod1d, GRNSPEC *grn, real_t k0, real_t ampk, real_t vmin, real_t tol, bool print_log);
