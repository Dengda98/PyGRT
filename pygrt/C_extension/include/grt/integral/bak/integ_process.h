/**
 * @file   integ_process.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 * 
 * 使用结构体来管理与波数积分相关的参数和方法
 * 
 */

#pragma once

#include <stdio.h>
#include <stdbool.h>

#include "grt/common/const.h"
#include "grt/integral/bak/converg/methods.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/kernel.h"

#define GRT_GREENFN_L_LENGTH  15.0  ///< 默认特征长度系数，动态解自动选取时作为下限
#define GRT_GREENFN_L_OFFSET  10.0  ///< -L+o 的默认分界参数，分界波数为 offset/rmax

/** 波数积分参数和单次积分的运行状态 */
typedef struct {
    real_t k0;                    ///< 用户参数 k0 经 \f$ \pi/hs \f$ 缩放后的零频项，
                                  ///< 与 \f$ ampk*\omega/vmin \f$ 共同确定搜索上界 kmax_ref；
                                  ///< hs=max(震源和台站深度差, 0.1)
    bool use_kmax_ref;            ///< 为 true 时直接将 kmax_ref 作为目标上限，不进行基于振幅的搜索
    real_t ampk;                  ///< 影响 kmax_ref 中频率相关项的系数，默认 2.0
    real_t vmin;                  ///< 参考最小速度，用于定义 kmax_ref

    real_t kcut;                  ///< DWM 和 Filon 积分的分界点，准备后为 DWM 实际末点

    bool applyFIM;                ///< 是否使用 FIM
    real_t filondk;               ///< FIM 的波数积分间隔

    bool applySAFIM;              ///< 是否使用 SAFIM
    real_t sa_tol;                ///< SAFIM 的收敛极限

    // 各频点在各自的副本中确定积分网格和收敛方法
    real_t dk;                    ///< DWM 的积分间隔，必要时按最少采样点数收紧
    real_t kmax;                  ///< 当前频率主积分的实际末点
    bool reached_kmax_ref;        ///< 对齐采样点前是否已达到参考上限
    GRT_CONVERG_METHODS converg;  ///< 候选收敛方法、实际启用的方法及其参数

    // 单次积分的统计文件，由 grt_KPROC_init_fstats 和 grt_KPROC_destroy_fstats 管理
    FILE *fstats[2];              ///< [0] 原始核函数，[1] 改造后的核函数
} K_INTEG_PROCESS;

/**
 * 初始化动态和静态解共用的积分参数，调用方另行设置参考上限的系数
 *
 * @param[out]  Kproc         波数积分参数
 * @param[in]   rmin          最小震中距
 * @param[in]   rmax          最大震中距
 * @param[in]   Length        DWM 特征长度系数
 * @param[in]   filonLength   FIM 特征长度系数
 * @param[in]   safilonTol    SAFIM 拟合误差限
 * @param[in]   filonCut      DWM 与 Filon 的分界参数
 * @param[in]   use_kmax_ref  是否跳过积分上限搜索
 * @param[in]   converg_mask  候选收敛方法
 */
void grt_KPROC_init(
    K_INTEG_PROCESS *Kproc, real_t rmin, real_t rmax, real_t Length, real_t filonLength, real_t safilonTol, real_t filonCut,
    bool use_kmax_ref, GRT_CONVERG_MASK converg_mask);

/**
 * 按当前频率确定积分上限、步长和收敛方法
 *
 * @param[in,out]  Kproc      波数积分参数
 * @param[in,out]  mstat      已更新频率的模型状态
 * @param[in]      kerfunc    动态或静态核函数
 * @param[in]      calc_upar  是否同时检查空间导数
 * @param[in]      kmax_low   动态解取实角频率除以参考最小速度，静态解取零
 * @param[in]      kmax_ref   积分上限的参考值
 * @return                    搜索时计算核函数的次数，跳过搜索时为零
 */
size_t grt_KPROC_prepare(K_INTEG_PROCESS *Kproc, MODEL1D_STATE *mstat, GRT_KernelFunc kerfunc, bool calc_upar, real_t kmax_low, real_t kmax_ref);

/**
 * 自动搜索未满足收敛判据时，警告参考上限不足并说明由此启用的方法
 *
 * @param[in]  Kproc  当前频点的波数积分参数
 * @param[in]  mod1d  一维模型
 * @param[in]  iw     频率索引，静态解取零
 * @param[in]  freqs  频率数组，静态解取 NULL
 */
void grt_KPROC_warn_kmax_ref(const K_INTEG_PROCESS *Kproc, const MODEL1D *mod1d, size_t iw, const real_t *freqs);

/**
 * 打开本次积分的核函数和峰谷统计文件
 *
 * @param[in]      nr        震中距数量
 * @param[in]      rs        震中距数组
 * @param[in]      statsstr  积分过程输出目录，为 NULL 时不记录
 * @param[in]      suffix    文件名后缀
 * @param[in,out]  Kproc     波数积分参数
 */
void grt_KPROC_init_fstats(
    const size_t nr, const real_t *rs,
    const char *statsstr, const char *suffix, K_INTEG_PROCESS *Kproc);

/**
 * 关闭本次积分的统计文件并释放文件指针数组
 *
 * @param[in]      nr     震中距数量
 * @param[in,out]  Kproc  波数积分参数
 */
void grt_KPROC_destroy_fstats(const size_t nr, K_INTEG_PROCESS *Kproc);

/**
 * 发起波数积分的总函数
 * 
 * @param[in,out]      mstat        `MODEL1D_STATE` 结构体指针
 * @param[in]          nr           震中距数量
 * @param[in]          rs           震中距数组 
 * @param[in,out]      Kproc         K_INTEG_PROCESS 结构体指针
 * @param[in]          calc_upar    是否计算位移u的空间导数
 * @param[in]          kerfunc      计算核函数的函数指针
 * 
 * @return    K_INTEG 结构体指针，对应着积分结果
 * 
 */
K_INTEG * grt_wavenumber_integral(
    MODEL1D_STATE *mstat, size_t nr, const real_t *rs, K_INTEG_PROCESS *Kproc, bool calc_upar, GRT_KernelFunc kerfunc);
