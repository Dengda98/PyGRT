/**
 * @file   dcm.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 *
 *     DCM 的校正系数
 *
 */

#pragma once

#include "grt/integral/k_integ.h"

/** 直接收敛方法在当前频率下的扣除和补偿系数 */
typedef struct {
    real_t kmax;             ///< 截止波数 K
    cplxChnlGrid QWV_cut;    ///< 截止点的位移核，启用 SAM 时使用余核
    cplxChnlGrid QWVz_cut;   ///< 截止点的深度导数核，启用 SAM 时使用余核
    bool has_tail;           ///< 是否补回 B/k^2 尾项
    cplxChnlGrid QWV_tail;   ///< 位移核的 B/K^2
    cplxChnlGrid QWVz_tail;  ///< 深度导数核除以 k 后的 B/K^2
} GRT_CONVERG_DCM_COEF;

/**
 * 扣除截止点处的常数项，深度导数按 k/K 缩放
 *
 * @param[in]      dcm        当前频率的 DCM 系数
 * @param[in]      k          当前波数
 * @param[in,out]  QWV        位移核
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in,out]  QWVz       深度导数核
 */
void grt_dcm_subtract(const GRT_CONVERG_DCM_COEF *dcm, real_t k, cplxChnlGrid QWV, bool calc_upar, cplxChnlGrid QWVz);

/**
 * 从含测度的核函数中扣除 DCM 在 k=0 处的常数项和一次项
 *
 * @param[in]      dcm        截止点系数
 * @param[in,out]  QWV0       位移核的常数项
 * @param[in,out]  QWV1       位移核的一次项系数
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in,out]  QWVz1      深度导数核的一次项系数
 */
void grt_dcm_subtract_k0(
    const GRT_CONVERG_DCM_COEF *dcm, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_upar, cplxChnlGrid QWVz1);

/**
 * 补回常数项的解析积分和可用的尾项
 *
 * @param[in]      nr    震中距个数
 * @param[in]      rs    震中距数组
 * @param[in]      dk    DWM 积分间隔
 * @param[in]      dcm   DCM 的截止点和尾项系数
 * @param[in,out]  K     波数积分结果
 */
void grt_dcm_correction(size_t nr, const real_t *rs, real_t dk, const GRT_CONVERG_DCM_COEF *dcm, K_INTEG *K);
