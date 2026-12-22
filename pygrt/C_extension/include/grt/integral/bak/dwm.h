/**
 * @file   dwm.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 以下代码实现的是 使用离散波数法求积分，参考：
 * 
 *         1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.  
 *         2. Yao Z. X. and D. G. Harkrider. 1983. A generalized refelection-transmission coefficient 
 *               matrix and discrete wavenumber method for synthetic seismograms. BSSA. 73(6). 1685-1699
 * 
 */

#pragma once 

#include <stdio.h>

#include "grt/common/model.h"
#include "grt/integral/kernel.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/bak/converg/methods.h"


/**
 * 传统的离散波数积分，结果以三维数组的形式返回，形状分别代表震中距、不同震源不同阶数
 * 和4种积分类型(p=0,1,2,3)
 * 动态解和静态解共用梯形积分的两端修正，左端点解析展开，右端点对核函数作后向差分
 * 波数循环内的采样点不足三个时，跳过右端点修正
 * 
 * @param[in,out] mstat         `MODEL1D_STATE` 结构体指针
 * @param[in]     dk            波数积分间隔
 * @param[in]     kmax          已按 dk 对齐的积分上限
 * @param[in]     correct_right 是否修正非零震中距的右端点，零震中距不续积分，不受此开关控制
 * @param[in]     nr            震中距个数
 * @param[in]     rs            震中距数组
 * @param[in]     converg       本次积分待使用的收敛方法
 * 
 * @param[in,out] K             积分状态及结果
 * 
 * @param[out]    fstats        核函数文件指针数组，分别保存原始核函数和改造后的核函数
 * @param[in]     kerfunc       静态解传入 grt_static_kernel，动态解传入 grt_stable_kernel 或 grt_kernel
 * 
 * @return  k        积分截至时的波数
 */
real_t grt_discrete_integ(
    MODEL1D_STATE *mstat, real_t dk, real_t kmax, bool correct_right,
    size_t nr, const real_t *rs, const GRT_CONVERG_METHODS *converg, K_INTEG *K, FILE *fstats[2], GRT_KernelFunc kerfunc);
