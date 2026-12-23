/**
 * @file   ptam.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 *
 * 以下代码实现的是 峰谷平均法 ，参考：
 *
 *         1. 张海明. 2021. 地震学中的Lamb问题（上）. 科学出版社
 *         2. Zhang, H. M., Chen, X. F., & Chang, S. (2003).
 *               An efficient numerical method for computing synthetic seismograms
 *               for a layered half-space with sources and receivers at close or same depths.
 *               Seismic motion, lithospheric structures, earthquake and volcanic sources:
 *               The Keiiti Aki volume, 467-486.
 *
 */

#pragma once

#include <stdio.h>

#include "grt/common/const.h"

#define GRT_PTAM_EXTREMA_COUNT  36  ///< 每个积分分量用于峰谷平均的极值点个数

/** 每个震中距对应一组 PTAM 统计文件，峰谷搜索的工作数组只在续积分期间分配 */
typedef struct {
    FILE *kernel;   ///< 续积分实际使用的核函数
    FILE *extrema;  ///< 积分峰谷值
} GRT_CONVERG_PTAM_STATS;

/** 一个震中距下位移或某一空间导数的峰谷序列 */
typedef struct {
    real_t dk;                                     ///< 波数步长
    size_t waits_max;                              ///< 最多等待的采样点数
    realIntegGrid *positions;                      ///< 峰谷波数，不记录时为 NULL
    cplxIntegGrid delta;                           ///< 上一个区间的积分增量
    sizeIntegGrid waits;                           ///< 距上次极值的采样点数
    sizeIntegGrid count;                           ///< 已记录的极值个数
    cplxIntegGrid values[GRT_PTAM_EXTREMA_COUNT];  ///< 极值处的复数积分值
} GRT_CONVERG_PTAM_SERIES;

/**
 * 为已清零的峰谷序列设置采样参数
 *
 * @param[in,out]  series     当前峰谷序列
 * @param[in]      r          非零震中距
 * @param[in]      dk         波数步长
 * @param[out]     positions  峰谷波数的存储空间，不记录时传入 NULL
 */
void grt_ptam_prepare(GRT_CONVERG_PTAM_SERIES *series, real_t r, real_t dk, realIntegGrid *positions);

/**
 * 根据中间点的积分值和左右区间增量收集峰谷
 *
 * @param[in,out]  series     当前峰谷序列
 * @param[in]      center     中间点的积分值
 * @param[in]      right      右侧区间的积分增量
 * @param[in]      k          右端点波数
 * @return                    所有有效分量是否已收集完毕
 */
bool grt_ptam_collect(GRT_CONVERG_PTAM_SERIES *series, const cplxIntegGrid center, const cplxIntegGrid right, real_t k);

/**
 * 相邻峰谷递归取平均，直到每个分量仅剩一个值
 *
 * @param[in,out]  series  已收集完整的峰谷序列
 * @param[out]     sum     缩减后的积分值
 */
void grt_ptam_average(GRT_CONVERG_PTAM_SERIES *series, cplxIntegGrid sum);

/**
 * 记录峰谷平均法的极值点
 *
 * @param[out]  f0   二进制文件指针
 * @param[in]   Kpt  各极值点对应的波数
 * @param[in]   Fpt  各极值点对应的积分值，尚未乘入公共系数
 */
void grt_write_stats_ptam(FILE *f0, const realIntegGrid *Kpt, const cplxIntegGrid *Fpt);
