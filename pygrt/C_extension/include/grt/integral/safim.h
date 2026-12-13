/**
 * @file   safim.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-4-27
 * 
 * 以下代码实现的是自适应Filon积分，参考：
 * 
 *         Chen, X., and H. Zhang (2001). An Efficient Method for Computing Green’s Functions for a 
 *         Layered Half-Space at Large Epicentral Distances, Bulletin of the Seismological Society of America 91, 
 *         no. 4, 858–869, doi: 10.1785/0120000113.
 *               
 */

#pragma once 

#include <stdio.h>

#include "grt/common/const.h"
#include "grt/common/model.h"
#include "grt/integral/kernel.h"
#include "grt/integral/k_integ.h"



/**
 * 自适应Filon积分, 在大震中距下对Bessel函数取零阶近似，得
 * \f[
 * J_m(x) \approx \sqrt{\frac{2}{\pi x}} \cos(x - \frac{m \pi}{2} - \frac{\pi}{4})
 * \f]
 * 其中\f$x=kr\f$
 * 普通项拟合 sqrt(k)*F(k,w)，近场项(p=1)拟合 (qm+vm)/sqrt(k)
 * 自适应采样依据普通项及其 z 偏导，近场项沿用相同分段进行积分
 * 位移空间偏导也包含近场项，径向偏导沿用大 kr 下的简化
 * 
 * 
 * @param[in,out]  mstat         `MODEL1D_STATE` 结构体指针
 * @param[in]      k0            DWM 的结束波数，须大于零
 * @param[in]      dk0           DWM 的波数积分间隔
 * @param[in]      tol           自适应Filon积分的采样精度
 * @param[in]      kmax          波数积分的上限
 * @param[in]      kref          k 超过正的 kref 后仅检查 v 分量，kref 为 0 或从震源层到接收层存在液层时始终检查全部分量
 * @param[in]      nr            震中距数量
 * @param[in]      rs            震中距数组
 *
 * @param[in,out]  K             用于存储积分的结构体
 * 
 * @param[out]    fstats         核函数文件指针数组，分别保存原始核函数和改造后的核函数
 * @param[in]     kerfunc        计算核函数的函数指针
 * 
 * @return  k        积分截至时的波数
 */
real_t grt_sa_filon_integ(
    MODEL1D_STATE *mstat, real_t k0, real_t dk0, real_t tol, real_t kmax, real_t kref,
    size_t nr, real_t *rs, K_INTEG *K, FILE *fstats[2], GRT_KernelFunc kerfunc);


