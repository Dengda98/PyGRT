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
#include "grt/integral/k_integ.h"
#include "grt/integral/kernel.h"

#define GRT_GREENFN_L_OFFSET 10.0  ///< -L+o 的默认分界参数，分界波数为 offset/rmax

// 波数积分收敛方法
typedef enum {
    K_INTEG_CONVERG_AUTO = 0,  ///< 默认收敛处理由程序根据情况来决定
    K_INTEG_CONVERG_REFUSE,  ///< 绝对不做收敛处理
    K_INTEG_CONVERG_DCM,   ///< 直接收敛法
    K_INTEG_CONVERG_PTAM       ///< 峰谷平均法
} K_INTEG_CONVERG_METHOD;

#define GRT_EXPLAIN_CVGMETHOD(code) (\
    (code == K_INTEG_CONVERG_AUTO)     ? "Auto" : \
    (code == K_INTEG_CONVERG_REFUSE)      ? "No Convergence" : \
    (code == K_INTEG_CONVERG_DCM)         ? "Direct Convergence Method" : \
    (code == K_INTEG_CONVERG_PTAM)        ? "Peak-Trough Averaging Method" : \
    "Unsupported code" \
)

// 描述不同波数积分方法的结构体
typedef struct {
    real_t k0;      ///< 用户参数 k0 经 \f$ \pi/hs \f$ 缩放后的零频项，
                    ///< 与 \f$ ampk*\omega/vmin \f$ 共同确定搜索上界 kmax_ref；
                    ///< hs=max(震源和台站深度差, 0.1)
    bool use_kmax_ref;  ///< 为 true 时直接将 kmax_ref 作为目标上限，不进行基于振幅的搜索
    real_t ampk;    ///< 影响 kmax_ref 中频率相关项的系数，默认 2.0
    real_t keps;    ///< 波数积分的收敛条件，要求在某震中距下所有格林函数都收敛；
                    ///< 为负数代表不提前判断收敛
    real_t vmin;    ///< 参考最小速度，用于定义 kmax_ref

    real_t kcut;    ///< DWM 和 Filon 积分的分界点

    real_t kmax;    ///< 波数积分的目标上限，默认在 [dk, kmax_ref] 内由振幅搜索确定，
                    ///< 程序运行中会随频率变动

    real_t dk;      ///< DWM 的波数积分间隔

    bool applyFIM;  ///< 是否使用 FIM
    real_t filondk; ///< FIM 的波数积分间隔

    bool applySAFIM;  ///< 是否使用 SAFIM
    real_t sa_tol;    ///< SAFIM 的收敛极限
    
    K_INTEG_CONVERG_METHOD cvgmet;  ///< 波数积分收敛方法
    
    FILE *fstats[2];            ///< [0] 原始核函数，[1] 改造后的核函数
    FILE *(*ptam_fstatsnr)[2];  ///< 每个震中距对应的 PTAM 文件，[0] 实际使用的核函数，[1] 积分峰谷值
    
} K_INTEG_PROCESS;


/**
 * 初始化 K_INTEG_PROCESS 结构体中的文件指针
 * 
 * @param[in]          nr           震中距数量
 * @param[in]          rs           震中距数组 
 * @param[in]          statsstr     积分过程输出目录
 * @param[in]          suffix       文件名后缀
 * @param[in,out]      Kproc         K_INTEG_PROCESS 结构体指针
 * 
 */
void grt_KPROC_init_fstats(
    const size_t nr, const real_t *rs, 
    const char *statsstr, const char *suffix, K_INTEG_PROCESS *Kproc);

/**
 * 关闭 K_INTEG_PROCESS 结构体中的文件指针，并释放内存
 * 
 * @param[in]          nr           震中距数量
 * @param[in,out]      Kproc         K_INTEG_PROCESS 结构体指针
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
    MODEL1D_STATE *mstat, size_t nr, real_t *rs, K_INTEG_PROCESS *Kproc, bool calc_upar, GRT_KernelFunc kerfunc);
