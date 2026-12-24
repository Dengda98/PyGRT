/**
 * @file   kernel.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-04-06
 * 
 *    动态或静态下计算核函数的函数指针
 * 
 */


#pragma once 

#include "grt/common/model.h"

/**
 * 动态和静态解均返回核函数及其 z 导数，单力源已含测度 k，矩源由积分方法补入
 */
typedef void (*GRT_KernelFunc) (MODEL1D_STATE *mstat, const cplx_t k, cplxChnlGrid QWV, bool calc_uiz, cplxChnlGrid QWV_uiz);

/** 单个波数处的核函数样点，测度约定与 GRT_KernelFunc 一致 */
typedef struct {
    real_t k;           ///< 水平波数
    cplxChnlGrid QWV;   ///< 位移核
    cplxChnlGrid QWVz;  ///< 深度导数核
} GRT_KERNEL_SAMPLE;

/**
 * kernel函数根据(5.5.3)式递推计算广义反射透射矩阵， 再根据公式得到
 * 
 *  1.EX 爆炸源， (P0)   
 *  2.VF  垂直力源, (P0, SV0)  
 *  3.HF  水平力源, (P1, SV1, SH1)  
 *  4.DC  剪切源, (P0, SV0), (P1, SV1, SH1), (P2, SV2, SH2)  
 *
 *  的 \f$ q_m, w_m, v_m \f$ 系数(\f$ m=0,1,2 \f$), 
 *
 *  VF 和 HF 的位移与深度导数均已包含积分测度 k
 *
 *  eg. DC_qwv[i][j]表示 \f$ m=i \f$ 阶时的 \f$ q_m(j=0), w_m(j=1), v_m(j=2) \f$ 系数
 *
 * 在递推得到广义反射透射矩阵后，计算位移系数的公式本质是类似的，但根据震源和接受点的相对位置，
 * 空间划分为多个层，公式也使用不同的矩阵，具体为
 *
 *
 * \f[
 * \begin{array}{c}
 * \\\\  \hline
 * \hspace{5cm}\text{Free Surface(自由表面)}\hspace{5cm} \\\\ 
 * \text{...} \\\\  \hline
 * \text{Source/Receiver interface(震源/接收虚界面) (A面)} \\\\ 
 * \text{...} \\\\  \hline
 * \text{Receiver/Source interface(接收/震源虚界面) (B面)} \\\\ 
 * \text{...} \\\\  \hline
 * \text{Lower interface(底界面)} \\\\ 
 * \text{...} \\
 * \text{(无穷深)} \\
 * \text{...} \\ 
 * 
 * 
 * \end{array}
 * \f]
 *
 *  界面之间构成一个广义层，每个层都对应2个反射系数矩阵RD/RU和2个透射系数矩阵TD/TU,
 *  根据公式的整理结果，但实际需要的矩阵为：
 *  
 * |  广义层   | **台站在震源上方** | **台站在震源下方** |
 * |----------|-------------------|-------------------|
 * | FS (震源 <-> 表面) | RU             | RD, RU, TD, TU |
 * | FR (接收 <-> 表面) | RD, RU, TD, TU |       /        |
 * | RS (震源 <-> 接收) | RD, RU, TD, TU | RD, RU, TD, TU |
 * | SL (震源 <-> 底面) | RD             | RD             |
 * | RL (接收 <-> 底面) |       /        | RD             |
 * 
 * 
 *
 * 
 *  @note 关于与自由表面相关的系数矩阵要注意，FS表示(z1, zR+)之间的效应，但通常我们
 *        定义KP表示(zK+, zP+)之间的效应，所以这里F表示已经加入了自由表面的作用，
 *        对应的我们使用ZR表示(z1+, zR+)的效应，FR和ZR也满足类似的递推关系。
 *  @note  从公式推导上，例如RD_RS，描述的是(zR+, zS-)的效应，但由于我们假定
 *         震源位于介质层内，则z=zS并不是介质的物理分界面，此时 \f$ D_{j-1}^{-1} * D_j = I \f$，
 *         故在程序可更方便的编写。（这个在静态情况下不成立，不能以此优化）
 *  @note  接收点位于自由表面的情况 不再单独考虑，合并在接受点浅于震源的情况
 *
 *
 *  为了尽量减少冗余的计算，且保证程序的可读性，可将震源层和接收层抽象为A,B层，
 *  即空间划分为FA,AB,BL, 计算这三个广义层的系数矩阵，再讨论震源层和接收层的深浅，
 *  计算相应的矩阵。  
 *
 *  @param[in,out]     mstat       `MODEL1D_STATE` 结构体指针
 *  @param[in]     k               复数波数
 *  @param[out]    QWV             不同震源，不同阶数的核函数 \f$ q_m, w_m, v_m \f$
 *  @param[in]     calc_uiz        是否计算ui_z（位移u对坐标z的偏导）
 *  @param[out]    QWV_uiz         不同震源，不同阶数的核函数对z的偏导 \f$ \frac{\partial q_m}{\partial z}, \frac{\partial w_m}{\partial z}, \frac{\partial v_m}{\partial z} \f$
 * 
 */
void grt_kernel(MODEL1D_STATE *mstat, const cplx_t k, cplxChnlGrid QWV, bool calc_uiz, cplxChnlGrid QWV_uiz);

/**
 * 动态积分核到理论核的系数，固体源 kb2/(rho*omega^2) = 1/mu
 * @param[in]  mstat  当前频率的模型状态
 * @return            用于格林函数频谱和理论核，积分采样文件不含此系数
 */
static inline cplx_t grt_kernel_spectrum_coef(const MODEL1D_STATE *mstat)
{
    size_t isrc = mstat->mod1d->isrc;
#ifdef WITH_BAK
    const bool use_potential = true;
#else
    const bool use_potential = mstat->mod1d->isLiquid[isrc];
#endif
    if(use_potential){
        return -1.0/(4.0*PI*mstat->mod1d->Rho[isrc])/GRT_SQUARE(mstat->omega);
    }
    return -1.0/(4.0*PI*mstat->layers[isrc].mu);
}

/** 构建广义反射透射系数矩阵。作为 kernel 函数中的第一部分 */
void grt_GRT_matrix(MODEL1D_STATE *mstat, const cplx_t k);

/** 从广义 R/T 矩阵出发，计算每个震源对应的核函数 QWV。 作为 kernel 函数中的第二部分 */
void grt_GRT_build_QWV(MODEL1D_STATE *mstat, cplxChnlGrid QWV, bool calc_uiz, cplxChnlGrid QWV_uiz);

/** 静态解核函数，单力源及其深度导数均已包含测度 k，k=0 时不支持双自由边界 */
void grt_static_kernel(MODEL1D_STATE *mstat, const cplx_t k, cplxChnlGrid QWV, bool calc_uiz, cplxChnlGrid QWV_uiz);

/** 静态广义反射透射系数矩阵 */
void grt_static_GRT_matrix(MODEL1D_STATE *mstat, const cplx_t k);

/** 静态 QWV */
void grt_static_GRT_build_QWV(MODEL1D_STATE *mstat, cplxChnlGrid QWV, bool calc_uiz, cplxChnlGrid QWV_uiz);

#ifdef WITH_BAK
/**
 * 由层内状态传播矩阵的一阶展开计算全固体弹性模型的静态核，深度导数核的常数项为零
 *
 * @param[in]   mstat     静态模型状态
 * @param[out]  QWV0      含测度的位移核在 k=0 处的值
 * @param[out]  QWV1      含测度的位移核在 k=0 处的波数导数
 * @param[in]   calc_uiz  是否计算深度导数
 * @param[out]  QWVz1     含测度的深度导数核在 k=0 处的波数导数
 */
void grt_static_kernel_k0(const MODEL1D_STATE *mstat, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_uiz, cplxChnlGrid QWVz1);

/**
 * 提出测度 k，用一次零波数传播计算动态核的一阶展开，深度导数核的常数项为零
 *
 * @param[in,out]  mstat     当前频率的模型状态
 * @param[out]     QWV0      含测度的位移核在 k=0 处的值
 * @param[out]     QWV1      含测度的位移核在 k=0 处的波数导数
 * @param[in]      calc_uiz  是否计算深度导数
 * @param[out]     QWVz1     含测度的深度导数核在 k=0 处的波数导数
 */
void grt_kernel_k0(MODEL1D_STATE *mstat, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_uiz, cplxChnlGrid QWVz1);

/**
 * 静态核与原始动态核之间的转换系数，固体震源使用 S 波慢度，液体爆炸源使用 P 波慢度
 *
 * @param[in]  mstat  当前频率的模型状态
 * @return            动态解取 -omega^2*s^2，静态解取 1
 */
static inline cplx_t grt_static_kernel_scale(const MODEL1D_STATE *mstat)
{
    if(mstat->omega == 0.0){
        return 1.0;
    }
    const MODEL1D *mod = mstat->mod1d;
    size_t isrc = mod->isrc;
    cplx_t s2 = mod->isLiquid[isrc] ? mstat->layers[isrc].sa2 : mstat->layers[isrc].sb2;
    return -GRT_SQUARE(mstat->omega)*s2;
}

/** 当前模型及边界条件是否支持大慢度近似 */
static inline bool grt_supports_large_p(const MODEL1D *mod1d)
{
    // 双自由边界的长波弯曲模态使静态展开不再可靠
    if(mod1d->topbound == GRT_BOUND_FREE && mod1d->botbound == GRT_BOUND_FREE){
        return false;
    }
    return !mod1d->hasLiquid || (mod1d->isOcean && mod1d->topbound == GRT_BOUND_FREE && mod1d->botbound == GRT_BOUND_HALFSPACE);
}

/**
 * 对支持大慢度近似的模型，P-SV 波在大慢度区使用静态核加惯性修正，
 * 其他模型直接计算动态解，SH 波及其深度导数始终使用目标频率下的动态解
 *
 * @param[in,out]  mstat     当前频率的模型状态，R/T 矩阵仅作计算中间量
 * @param[in]      k         水平波数
 * @param[out]     QWV       动态位移核函数
 * @param[in]      calc_uiz  是否计算深度导数
 * @param[out]     QWV_uiz   动态位移核函数的深度导数
 */
void grt_stable_kernel(MODEL1D_STATE *mstat, cplx_t k, cplxChnlGrid QWV, bool calc_uiz, cplxChnlGrid QWV_uiz);

#define GRT_DYNAMIC_KERNEL grt_stable_kernel
#else
#define GRT_DYNAMIC_KERNEL grt_kernel
#endif
