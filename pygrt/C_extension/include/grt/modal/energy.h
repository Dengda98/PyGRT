/**
 * @file   energy.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-07
 * 
 * 根据每层界面波场振幅，计算能量积分和群速度
 * 
 */

#pragma once

#include "grt/common/model.h"
#include "grt/common/const.h"
#include "grt/modal/modal_def.h"


/**
 * 计算 Rayleigh 波的能量积分和敏感核
 * 
 * @param[in]      mstat                 模型结构体指针
 * @param[in]      wave_below            每层 z_j+ 的波场振幅
 * @param[in]      wave_above            每层 z_j- 的波场振幅
 * @param[in]      eigfnmet              本征函数数据结构体指针
 * @param[out]     eigfn                 某频率某本征值的本征函数及相关
 * 
 */
void grt_energy_integrals_Rayl(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_RAYL_DIM], const cplx_t (*wave_above)[GRT_RAYL_DIM],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn);


/**
 * 计算 Love 波的能量积分和敏感核
 * 
 * @param[in]      mstat                 模型结构体指针
 * @param[in]      wave_below            每层 z_j+ 的波场振幅
 * @param[in]      wave_above            每层 z_j- 的波场振幅
 * @param[in]      eigfnmet              本征函数数据结构体指针
 * @param[out]     eigfn                 某频率某本征值的本征函数及相关
 * 
 */
void grt_energy_integrals_Love(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_LOVE_DIM], const cplx_t (*wave_above)[GRT_LOVE_DIM],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn);


/** 计算能量积分, 合并 energy_integrals_Rayl(Love) */
void grt_energy_integrals(
    const MODEL1D_STATE *mstat, const DISPER_TYPE wtype, const size_t ncols, 
    const cplx_t (*wave_below)[ncols], const cplx_t (*wave_above)[ncols],
    const EIGENFN_INFO *eigfnmet, EIGENFN *eigfn);

