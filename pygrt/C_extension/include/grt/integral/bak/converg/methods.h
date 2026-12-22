/**
 * @file   methods.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-16
 *
 * 波数积分收敛方法的组合及参数
 */

#pragma once

#include "grt/integral/bak/dcm0.h"
#include "grt/integral/bak/converg/ptam.h"
#include "grt/integral/bak/converg/sam.h"

/** 单个收敛方法占一位 */
typedef enum {
    GRT_CONVERG_METHOD_NONE  = 0,       ///< 不使用收敛方法
    GRT_CONVERG_METHOD_SAM_1 = 1 << 0,  ///< 半解析法，Hisada 局部路径展开
    GRT_CONVERG_METHOD_DCM   = 1 << 1,  ///< 直接收敛法
    GRT_CONVERG_METHOD_PTAM  = 1 << 2   ///< 峰谷平均法
} GRT_CONVERG_METHOD_TYPE;

typedef unsigned int GRT_CONVERG_MASK;  ///< 多个收敛方法按位或得到的组合

/** 按用途组合收敛方法，可直接与 requested_mask 或 enabled_mask 做位运算 */
enum {
    GRT_CONVERG_MASK_DEFAULT             = GRT_CONVERG_METHOD_SAM_1 | GRT_CONVERG_METHOD_DCM,   ///< -C 的默认组合
    GRT_CONVERG_MASK_MODIFY_KMAX_KERNEL  = GRT_CONVERG_METHOD_SAM_1,                            ///< 搜索上限和计算截止点系数前扣除
    GRT_CONVERG_MASK_MODIFY_KERNEL       = GRT_CONVERG_METHOD_SAM_1 | GRT_CONVERG_METHOD_DCM,   ///< 数值积分时逐点扣除
    GRT_CONVERG_MASK_NONZERO_ONLY        = GRT_CONVERG_METHOD_DCM   | GRT_CONVERG_METHOD_PTAM,  ///< 仅用于非零震中距
    GRT_CONVERG_MASK_TRIGGER_AT_KMAX_REF = GRT_CONVERG_METHOD_DCM   | GRT_CONVERG_METHOD_PTAM,  ///< 达到参考上限时启用

    // DWM 先扣除公共项，累加零震中距后再扣除非零震中距的额外项
    GRT_CONVERG_MASK_KERNEL_COMMON  = GRT_CONVERG_MASK_MODIFY_KERNEL & ~GRT_CONVERG_MASK_NONZERO_ONLY,
    GRT_CONVERG_MASK_KERNEL_NONZERO = GRT_CONVERG_MASK_MODIFY_KERNEL &  GRT_CONVERG_MASK_NONZERO_ONLY
};

#define GRT_CONVERGE_HAS_ANY(mask, methods)  (((mask) & (methods)) != 0)  ///< 是否包含 methods 中的任一方法

#define GRT_CONVERGE_HAS_SAM_1(mask)  GRT_CONVERGE_HAS_ANY(mask, GRT_CONVERG_METHOD_SAM_1)  ///< 是否包含半解析法 S1
#define GRT_CONVERGE_HAS_DCM(mask)    GRT_CONVERGE_HAS_ANY(mask, GRT_CONVERG_METHOD_DCM)    ///< 是否包含直接收敛法
#define GRT_CONVERGE_HAS_PTAM(mask)   GRT_CONVERGE_HAS_ANY(mask, GRT_CONVERG_METHOD_PTAM)   ///< 是否包含峰谷平均法

/** 单次波数积分的收敛方法组合及参数，由 K_INTEG_PROCESS 持有 */
typedef struct {
    GRT_CONVERG_MASK requested_mask;     ///< -C 指定的候选方法
    GRT_CONVERG_MASK enabled_mask;       ///< 当前频点实际启用的方法
    GRT_CONVERG_SAM_PATHS sam;           ///< 启用 SAM 时使用的局部路径展开
    GRT_CONVERG_DCM_COEF dcm;            ///< 启用 DCM 时使用的截止点和尾项系数
    GRT_CONVERG_PTAM_STATS *ptam;        ///< 按震中距排列，未记录 PTAM 时为 NULL
} GRT_CONVERG_METHODS;
