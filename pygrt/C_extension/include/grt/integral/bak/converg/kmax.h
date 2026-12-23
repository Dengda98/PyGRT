/**
 * @file   kmax.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-06
 *
 * 根据核函数的收敛特征估计波数积分上限
 *
 */

#pragma once

#include "grt/integral/bak/converg/methods.h"
#include "grt/integral/kernel.h"

/**
 * 在参考上限以内尝试提前截断波数积分，调用前须按当前频率更新 mstat
 *
 * 从 max(kmax_init, 1.15*kmax_low) 开始至参考上限等分 200 段扫描，
 * 同深且选择 DCM 时检查常数尾部，其余情况检查是否趋零，启用 SAM 时两种判据均检查余核
 *
 * @param[in,out]  mstat      已设置频率的模型状态
 * @param[in]      kerfunc    待检查的核函数
 * @param[in,out]  converg    搜索积分上限时考虑的收敛方法，DCM 在此记录截止点系数及尾项
 * @param[in]      calc_upar  是否同时检查空间导数
 * @param[in]      kmax_init  积分步长 dk
 * @param[in]      kmax_low   动态解取实角频率除以参考最小速度，静态解取零
 * @param[in]      kmax_ref   搜索区间的上界（经验公式）
 * @param[out]     Ncount     搜索过程中计算核函数的次数，可为 NULL
 * @return                    估计的 kmax
 */
real_t grt_predict_kmax(
    MODEL1D_STATE *mstat, GRT_KernelFunc kerfunc, GRT_CONVERG_METHODS *converg, bool calc_upar,
    real_t kmax_init, real_t kmax_low, real_t kmax_ref, size_t *Ncount);
