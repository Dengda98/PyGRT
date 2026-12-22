/**
 * @file   converg.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-16
 *
 * 波数积分收敛方法的选择、核函数改造和积分后处理
 */

#pragma once

#include "grt/integral/bak/converg/methods.h"
#include "grt/integral/kernel.h"
#include "grt/integral/k_integ.h"

/**
 * 解析波数积分的收敛算法
 *
 * @param[in]  arg  -C 选项的参数
 * @return          收敛方法掩码
 */
GRT_CONVERG_MASK grt_converg_parse(const char *arg);

/**
 * 搜索上限前按源台层位选定 SAM 和同深 DCM 渐近检验
 *
 * @param[in,out]  converg     候选收敛方法及搜索上限前启用的方法
 * @param[in]      mstat       已更新频率的模型状态
 */
void grt_converg_select(GRT_CONVERG_METHODS *converg, const MODEL1D_STATE *mstat);

/**
 * 按当前阶段允许的方法筛选已启用的扣除项，供上限试算和 DWM 分步扣除使用
 *
 * @param[in]      converg    已启用的收敛方法及其参数
 * @param[in]      methods    本次允许扣除的收敛方法
 * @param[in]      k          非负波数
 * @param[in,out]  QWV        位移核
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in,out]  QWVz       深度导数核
 */
static inline void grt_converg_modify_kernel(
    const GRT_CONVERG_METHODS *converg, GRT_CONVERG_MASK methods, real_t k, cplxChnlGrid QWV, bool calc_upar, cplxChnlGrid QWVz)
{
    if(converg == NULL){
        return;
    }
    methods &= converg->enabled_mask;
    if(GRT_CONVERGE_HAS_SAM_1(methods)){
        grt_sam_subtract(&converg->sam, k, QWV, calc_upar, QWVz);
    }
    if(GRT_CONVERGE_HAS_DCM(methods)){
        grt_dcm_subtract(&converg->dcm, k, QWV, calc_upar, QWVz);
    }
}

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
 * 按 DWM 的扣除顺序修正核在 k=0 处的值和波数导数，各震源均已计入测度 k
 *
 * @param[in]      converg    本次积分启用的收敛方法
 * @param[in]      methods    本次允许扣除的收敛方法
 * @param[in,out]  QWV0       位移核的常数项
 * @param[in,out]  QWV1       位移核的一次项系数
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in,out]  QWVz1      深度导数核的一次项系数
 */
void grt_converg_modify_k0(
    const GRT_CONVERG_METHODS *converg, GRT_CONVERG_MASK methods, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_upar, cplxChnlGrid QWVz1);

/**
 * 确定上限后选定实际使用的方法，保留搜索得到的尾项并初始化截止点系数
 *
 * @param[in,out]  converg           本次积分实际启用的收敛方法及其参数
 * @param[in,out]  mstat             已更新频率的模型状态
 * @param[in]      kerfunc           动态或静态核函数
 * @param[in]      calc_upar         是否计算空间导数
 * @param[in]      kmax              主积分的实际末点
 * @param[in]      reached_kmax_ref  对齐采样点前是否已达到参考上限
 */
void grt_converg_init(
    GRT_CONVERG_METHODS *converg, MODEL1D_STATE *mstat, GRT_KernelFunc kerfunc, bool calc_upar, real_t kmax, bool reached_kmax_ref);

/**
 * 补回波数积分过程中扣除的解析项
 *
 * @param[in]      nr       震中距个数
 * @param[in]      rs       震中距数组
 * @param[in]      dk       DWM 的积分步长
 * @param[in]      converg  本次积分已启用的收敛方法
 * @param[in,out]  Kint     波数积分结果
 */
void grt_converg_correction(size_t nr, const real_t *rs, real_t dk, const GRT_CONVERG_METHODS *converg, K_INTEG *Kint);

/**
 * 静态均匀半空间可直接用 SAM 路径的解析积分，结果按 dk=1 归一化
 *
 * @param[in,out]  converg    候选收敛方法及启用 SAM 时的局部路径
 * @param[in]      mstat      静态模型状态
 * @param[in]      nr         震中距数量
 * @param[in]      rs         震中距数组
 * @param[in]      calc_upar  是否计算空间导数
 * @return                    解析积分结果，需要数值积分时返回 NULL
 */
K_INTEG *grt_converg_static_halfspace(GRT_CONVERG_METHODS *converg, const MODEL1D_STATE *mstat, size_t nr, const real_t *rs, bool calc_upar);
