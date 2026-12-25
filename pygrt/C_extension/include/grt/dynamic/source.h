/**
 * @file   source.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 以下代码实现的是 震源系数————爆炸源，垂直力源，水平力源，剪切源， 参考：
 * 
 *          1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.    
 *                 
 */

#pragma once 

#include "grt/common/const.h"
#include "grt/common/model.h"

/**
 * 根据公式 (4.6.6), (4.6.15), (4.6.21,26), (4.8.34) 计算动态震源系数
 * 震源辐射方向沿 z 轴向下为正，上行 s=-1，下行 s=+1
 * 数组下标 [i][j] 分别为震源类型和分量，液体为 P, 0, 0
 * 固体源提出震源层的 kb2 后按位移 q, w, v 排列
 * 垂直力源和水平力源的系数已并入波数积分测度 k，其余震源系数不含该因子
 *
 * @param[in]   mstat      模型状态
 * @param[out]  src_coefD  下行震源系数
 * @param[out]  src_coefU  上行震源系数
 */
void grt_source_coef(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU);

/**
 * 计算不含测度的震源间断，液体仅返回爆炸源
 * @param[in]  mstat  模型状态
 * @param[in]  iy     震源所在层
 * @param[out] jump   各源的 (q,w,sigma,tau) 间断
 */
void grt_source_jump_PSV(const MODEL1D_STATE *mstat, size_t iy, cplx_t jump[GRT_SRC_M_NUM][4]);

/**
 * 计算 SH 波震源间断，取下侧减上侧，不含单力源的波数积分测度
 * @param[in]  mstat  模型状态
 * @param[in]  iy     震源所在层
 * @param[out] jump   各源的 (v,tau_L) 间断
 */
void grt_source_jump_SH(const MODEL1D_STATE *mstat, size_t iy, cplx_t jump[GRT_SRC_M_NUM][2]);
