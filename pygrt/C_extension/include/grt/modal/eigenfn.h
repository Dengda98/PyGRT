/**
 * @file   eigenfn.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-07
 * 
 * 使用 广义反射透射系数矩阵 将某层的波场振幅传播到整个模型的物理层上下两侧，
 * 再计算任意深度的本征函数
 * 
 */

#pragma once

#include "grt/common/model.h"
#include "grt/common/const.h"
#include "grt/modal/modal_def.h"

/**
 * 仅为筛选后的频率和阶次补建缺失的 GRT 参考层
 *
 * @param[in]      mod1d                分层模型
 * @param[in,out]  result               筛选后的频散结果，已有参考层索引时保持不变
 * @param[in]      warn_missing         是否在补建前打印一次警告，内部频率偏移计算可关闭
 */
void grt_prepare_eigenfn_iref(MODEL1D *mod1d, EIGENFN_INFO *result, bool warn_missing);

#ifdef WITH_BAK
/**
 * 将参考层的 P-SV 波场传播到各物理界面两侧
 * 每侧依次存上行和下行两组振幅，固体采用当前基底，液体为 (P,0)
 * wave_below 有 n 行，wave_above 有 n+1 行，末行为半空间的零占位
 * 
 * @param[in,out]  mstat                 模型结构体指针
 * @param[in]      iref                  已知波场振幅的层位
 * @param[in]      wave                  已知 z_iref+ 波场振幅
 * @param[in]      other                 参考层上侧波场振幅，有限底界面参考层时为本层底面振幅
 * @param[out]     wave_below            每层 z_j+ 的波场振幅
 * @param[out]     wave_above            每层 z_j- 的波场振幅
 * 
 */
void grt_propagate_mode_Rayl(
    MODEL1D_STATE *mstat, const size_t iref, const cplx_t wave[GRT_RAYL_DIM], const cplx_t other[GRT_RAYL_DIM],
    cplx_t (*wave_below)[GRT_RAYL_DIM], cplx_t (*wave_above)[GRT_RAYL_DIM]);

/** 已知某个界面 z_j+ 上的波场振幅，计算模型每个分界面 z_j+ 和 z_j- 的波场振幅 SH */
void grt_propagate_mode_Love(
    MODEL1D_STATE *mstat, const size_t iref, const cplx_t wave[GRT_LOVE_DIM],
    cplx_t (*wave_below)[GRT_LOVE_DIM], cplx_t (*wave_above)[GRT_LOVE_DIM]);

/** 合并 propagate_mode_Rayl(Love) */
void grt_propagate_mode(
    MODEL1D_STATE *mstat, const DISPER_TYPE wtype, const size_t ncols, const size_t iref, 
    const cplx_t wave[ncols], const cplx_t other[ncols],
    cplx_t (*wave_below)[ncols], cplx_t (*wave_above)[ncols]);
#endif

/**
 * 按参考层确定的振幅比例恢复一个模态在所有界面两侧的波场
 * @param[in,out] state   模型状态
 * @param[in]     wtype   波型
 * @param[in]     ncols   每个界面的振幅个数
 * @param[in]     phase   相速度
 * @param[in]     iref    参考层
 * @param[out]    below   界面下侧振幅
 * @param[out]    above   界面上侧振幅，末尾含一行占位
 */
void grt_recover_mode(MODEL1D_STATE *state, DISPER_TYPE wtype, size_t ncols, real_t phase, size_t iref,
                      cplx_t (*below)[ncols], cplx_t (*above)[ncols]);

/**
 * 恢复指定深度的 Rayleigh 本征函数
 * @param[in]  mstat  模型状态
 * @param[in]  below  界面下侧振幅
 * @param[in]  above  界面上侧振幅
 * @param[in]  depth  采样深度
 * @param[in]  iy     采样层号
 * @param[out] state  (q,w,sigma,tau)
 * @param[out] dz     (q',w')，可为空
 */
void grt_get_eigenfn_single_depth_Rayl(const MODEL1D_STATE *mstat, const cplx_t (*below)[4], const cplx_t (*above)[4],
                                       real_t depth, size_t iy, cplx_t state[4], cplx_t dz[2]);

/**
 * 恢复指定深度的 Love 本征函数
 * @param[in]  mstat  模型状态
 * @param[in]  below  界面下侧振幅
 * @param[in]  above  界面上侧振幅
 * @param[in]  depth  采样深度
 * @param[in]  iy     采样层号
 * @param[out] state  (v,tau_L,0,0)
 * @param[out] dz     位移深度导数，可为空
 */
void grt_get_eigenfn_single_depth_Love(const MODEL1D_STATE *mstat, const cplx_t (*below)[2], const cplx_t (*above)[2],
                                       real_t depth, size_t iy, cplx_t state[4], cplx_t *dz);

/**
 * 计算多个深度处的本征函数 P-SV
 * 
 * @param[in]      mstat                 模型结构体指针
 * @param[in]      wave_below            每层 z_j+ 的波场振幅
 * @param[in]      wave_above            每层 z_j- 的波场振幅
 * @param[in]      eigfnmet              本征函数数据结构体指针
 * @param[out]     eigfn                 某频率某本征值的本征函数及相关
 * 
 */
void grt_get_eigenfn_depths_Rayl(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_RAYL_DIM], const cplx_t (*wave_above)[GRT_RAYL_DIM],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn);

/** 计算多个深度处的本征函数 SH */
void grt_get_eigenfn_depths_Love(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_LOVE_DIM], const cplx_t (*wave_above)[GRT_LOVE_DIM],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn);

/** 合并 get_eigenfn_depths_Rayl(Love)  */
void grt_get_eigenfn_depths(
    const MODEL1D_STATE *mstat, const DISPER_TYPE wtype, const size_t ncols, 
    const cplx_t (*wave_below)[ncols], const cplx_t (*wave_above)[ncols],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn);

/**
 * 计算本征函数、能量积分、群速度及分层敏感核，统一管理结果内存和工作缓冲区
 * result 由 grt_init_eigenfn_info 或 grt_filter_eigenfn_info 初始化，仅计算一次
 * 缺失的 c_roots_iref 仅为 result 中选定的频率和阶次补建，并打印警告
 * 群速度核默认使用已有频率差分，group_kernel_shift 为正时偏移频率后重新计算并差分
 * 外层已并行时仅使用当前线程，否则按频率并行
 *
 * @param[in]      mod1d                与频散结果对应的分层模型
 * @param[in,out]  result               已有频散结果，新增数组随 grt_free_eigenfn_info 一并释放
 * @param[in]      options              输出选择及深度采样，调用期间仅借用
 */
void grt_compute_eigenfn(MODEL1D *mod1d, EIGENFN_INFO *result, const EIGENFN_OPTIONS *options);
