/**
 * @file   ptam_integ.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-16
 *
 * 主积分末点之后的离散波数续积分与峰谷平均
 */

#pragma once

#include "grt/integral/bak/converg/methods.h"
#include "grt/integral/kernel.h"
#include "grt/integral/k_integ.h"

/**
 * 主积分结束后在余核上续积分，用峰谷平均法更新积分值
 *
 * @param[in,out]  mstat    模型状态
 * @param[in]      k0       主积分实际结束的波数
 * @param[in]      dk       DWM 的积分步长
 * @param[in]      nr       震中距个数
 * @param[in]      rs       震中距数组
 * @param[in]      converg  续积分待使用的收敛方法
 * @param[in,out]  K        积分状态及结果
 * @param[in]      kerfunc  动态或静态核函数
 */
void grt_ptam_integrate(
    MODEL1D_STATE *mstat, real_t k0, real_t dk, size_t nr, const real_t *rs,
    const GRT_CONVERG_METHODS *converg, K_INTEG *K, GRT_KernelFunc kerfunc);
