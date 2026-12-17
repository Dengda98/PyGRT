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
 * 数组下标 [i][j] 分别为震源类型和波型，j = 0, 1, 2 对应 P, SV, SH
 * 垂直力源和水平力源的系数已并入波数积分测度 k，其余震源系数不含该因子
 *
 * @param[in]   mstat      模型状态
 * @param[out]  src_coefD  下行震源系数
 * @param[out]  src_coefU  上行震源系数
 */
void grt_source_coef(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU);

/**
 * 计算 P-SV 波的动态震源系数
 * 参数同 grt_source_coef
 */
void grt_source_coef_PSV(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU);

/**
 * 计算 SH 波的动态震源系数，全波 SH 振幅已吸收接收矩阵中的 k
 * 参数同 grt_source_coef
 */
void grt_source_coef_SH(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU);

/**
 * 提出所有震源的公共测度 k 后，计算 k=0 处的动态震源系数
 *
 * @param[in]   mstat      已更新到零波数的模型状态
 * @param[out]  src_coefD  下行震源系数
 * @param[out]  src_coefU  上行震源系数
 */
void grt_source_coef_k0(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU);
