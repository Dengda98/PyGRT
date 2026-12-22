/**
 * @file   fim.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 以下代码实现的是基于线性插值的Filon积分，参考：
 * 
 *         1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.   
 *         2. 纪晨, 姚振兴. 1995. 区域地震范围的宽频带理论地震图算法研究. 地球物理学报. 38(4)    
 *               
 */

#pragma once 

#include <stdio.h>

#include "grt/common/const.h"
#include "grt/common/model.h"
#include "grt/integral/kernel.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/bak/converg/methods.h"


/**
 * 计算固定步长 FIM 在单个波数上的余弦项或正弦项，尚未乘入积分权重
 * 单力源乘 1/sqrt(k)，矩源乘 sqrt(k)，近场项另除以 kr
 *
 * @param[in]   k         正波数
 * @param[in]   r         非零震中距
 * @param[in]   iscos     是否计算余弦项，否则计算正弦项
 * @param[in]   QWV       位移核或深度导数核
 * @param[in]   calc_uir  是否计算径向导数
 * @param[out]  SUM       各阶被积函数的渐近近似
 */
void grt_int_Pk_filon(real_t k, real_t r, bool iscos, const cplxChnlGrid QWV, bool calc_uir, cplxIntegGrid SUM);

/**
 * 基于线性插值的Filon积分(5.9.6-11), 在大震中距下对Bessel函数取零阶近似，得
 * \f[
 * J_m(x) \approx \sqrt{\frac{2}{\pi x}} \cos(x - \frac{m \pi}{2} - \frac{\pi}{4})
 * \f]
 * 其中\f$x=kr\f$.
 * 
 * 
 * @param[in,out]  mstat         `MODEL1D_STATE` 结构体指针
 * @param[in]      k0            DWM 的结束波数，须大于零
 * @param[in]      dk0           DWM 的波数积分间隔
 * @param[in]      dk            Filon积分间隔
 * @param[in]      kmax          从 k0 起按 dk 对齐的积分上限
 * @param[in]      nr            震中距数量
 * @param[in]      rs            震中距数组
 * @param[in]      converg       本次积分待使用的收敛方法
 *
 * @param[in,out]  K             用于存储积分的结构体
 * 
 * @param[out]     fstats        核函数文件指针数组，分别保存原始核函数和改造后的核函数
 * @param[in]      kerfunc       计算核函数的函数指针
 * 
 * @return  k        积分截至时的波数
 */
real_t grt_linear_filon_integ(
    MODEL1D_STATE *mstat, real_t k0, real_t dk0, real_t dk, real_t kmax,
    size_t nr, const real_t *rs, const GRT_CONVERG_METHODS *converg, K_INTEG *K, FILE *fstats[2], GRT_KernelFunc kerfunc);


