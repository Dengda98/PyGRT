/**
 * @file   root_delta.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12
 *
 * 对分层介质的 Fast Delta Matrix 久期函数搜根
 * Love 波默认根据 Sturm-Liouville 理论通过位移节点计数划分含根区间
 */

#pragma once

#include "grt/common/model.h"
#include "grt/modal/modal_def.h"

/**
 * 对给定频率的 Fast Delta Matrix 久期函数搜根，按需建立 GRT 参考层索引
 *
 * @param[in,out]  mstat        已更新角频率的模型状态，Love 波传入待计算的连续固体区段，累计函数计算次数
 * @param[in]      options      搜根设置
 * @param[out]     eigv         当前频率的本征值
 */
void grt_delta_roots_single_freq(MODEL1D_STATE *mstat, const EIGENV_INFO *options, EIGENV *eigv);
