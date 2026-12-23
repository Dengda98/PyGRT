/**
 * @file   integral.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-18
 *
 * 有限波数区间的自适应积分
 */

#pragma once

#include "grt/common/model.h"
#include "grt/integral/k_integ.h"

/**
 * 对动态或静态核函数进行自适应波数积分，并用 DCM 校正尾项
 * 复频率为零时使用静态核，其余情况使用动态核
 * 九个等距节点中，以偶数节点作四次插值，奇数节点检验误差
 * 通过后对左右半段分别作五点四次插值积分，否则二分并复用已有样点
 *
 * @param[in,out]  mstat      当前频率的模型状态
 * @param[in]      nr         震中距个数
 * @param[in]      rs         震中距数组
 * @param[in]      kmax       波数积分上限
 * @param[in]      tol        自适应采样容差
 * @param[in]      calc_upar  是否计算空间导数
 * @param[in]      statsdir   统计文件目录，不输出时传 NULL
 * @param[in]      suffix     统计文件后缀，静态解取空字符串
 * @return                    各震中距的积分结果
 */
K_INTEG *grt_adaptive_integ(
    MODEL1D_STATE *mstat, size_t nr, const real_t *rs, real_t kmax, real_t tol, bool calc_upar,
    const char *statsdir, const char *suffix);
