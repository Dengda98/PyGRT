/**
 * @file   static_source.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-02-18
 * 
 * 以下代码实现的是 静态震源系数————爆炸源，垂直力源，水平力源，剪切源， 参考：
 *             1. 谢小碧, 姚振兴, 1989. 计算分层介质中位错点源静态位移场的广义反射、
 *                透射系数矩阵和离散波数方法[J]. 地球物理学报(3): 270-280.
 *
 */
#pragma once

#include "grt/common/const.h"
#include "grt/common/model.h"

/**
 * 计算静态震源系数，文献中仅提供剪切源的震源系数，其它震源系数重新推导
 * 数组下标 [i][j] 分别为震源类型和波型，j = 0, 1, 2 对应 P, SV, SH
 * 垂直力源和水平力源的系数已并入波数积分测度 k，其余震源系数不含该因子
 *
 * @param[in]   mstat      模型状态
 * @param[out]  src_coefD  下行震源系数
 * @param[out]  src_coefU  上行震源系数
 */
void grt_static_source_coef(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU);

/**
 * 计算 P-SV 波的静态震源系数
 * 参数同 grt_static_source_coef
 */
void grt_static_source_coef_PSV(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU);

/**
 * 计算 SH 波的静态震源系数
 * 参数同 grt_static_source_coef
 */
void grt_static_source_coef_SH(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU);
