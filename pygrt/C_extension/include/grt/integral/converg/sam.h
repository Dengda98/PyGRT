/**
 * @file   sam.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-12
 *
 *     半解析类方法
 */

#pragma once

#include "grt/common/model.h"
#include "grt/integral/k_integ.h"

/** SAM 中单条传播路径的系数 */
typedef struct {
    real_t h;            ///< 路径垂向总长度
    cplxChnlGrid C[4];   ///< 位移积分中 exp(-kh)*k^p 的系数
    cplxChnlGrid Cz[4];  ///< 深度导数积分中 exp(-kh)*k^(p+1) 的系数
} GRT_CONVERG_SAM_PATH;

/** 半解析收敛方法在当前频率下的路径展开 */
typedef struct {
    size_t npath;                   ///< 有效路径数，零表示不使用 SAM
    GRT_CONVERG_SAM_PATH paths[3];  ///< 同层直达及上下界面一次反射，或邻层一次透射
} GRT_CONVERG_SAM_PATHS;

/**
 * 按源台层位选取局部路径，计算与波数无关的系数
 *
 * @param[in]  mstat   已更新频率的模型状态，静态解取 omega=0
 * @param[out] sam     当前频率下的局部路径
 */
void grt_sam_prepare(const MODEL1D_STATE *mstat, GRT_CONVERG_SAM_PATHS *sam);

/**
 * 在非负波数处扣除局部渐近核
 *
 * @param[in]      sam        局部路径
 * @param[in]      k          水平波数
 * @param[in,out]  QWV        位移核
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in,out]  QWVz       深度导数核
 */
void grt_sam_subtract(const GRT_CONVERG_SAM_PATHS *sam, real_t k, cplxChnlGrid QWV, bool calc_upar, cplxChnlGrid QWVz);

/**
 * 从含测度的核函数中扣除 SAM 在 k=0 处的常数项和一次项
 *
 * @param[in]      sam        局部路径展开
 * @param[in,out]  QWV0       位移核的常数项
 * @param[in,out]  QWV1       位移核的一次项系数
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in,out]  QWVz1      深度导数核的一次项系数
 */
void grt_sam_subtract_k0(
    const GRT_CONVERG_SAM_PATHS *sam, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_upar, cplxChnlGrid QWVz1);

/**
 * 补回局部路径从零到无穷的解析积分
 *
 * @param[in]      nr    震中距个数
 * @param[in]      rs    震中距数组
 * @param[in]      dk    DWM 积分间隔
 * @param[in]      sam   SAM 的局部路径及其展开系数
 * @param[in,out]  K     波数积分结果
 */
void grt_sam_correction(size_t nr, const real_t *rs, real_t dk, const GRT_CONVERG_SAM_PATHS *sam, K_INTEG *K);
