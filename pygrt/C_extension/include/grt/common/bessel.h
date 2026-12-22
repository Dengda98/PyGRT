/**
 * @file   bessel.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 *
 * Bessel 函数及其有限区间幂矩和尾积分
 */

#pragma once

#include "grt/common/const.h"

/**
 * 计算Bessel函数 \f$ J_m(x), m=0,1,2 \f$ 
 * 
 * @param[in]   x          自变量 
 * @param[out]  bj0        \f$ J_0(x) \f$
 * @param[out]  bj1        \f$ J_1(x) \f$
 * @param[out]  bj2        \f$ J_2(x) \f$
 * 
 */
void grt_bessel012(real_t x, real_t *bj0, real_t *bj1, real_t *bj2);


/**
 * 计算Bessel函数的一阶导数 \f$ J_m^{'}(x), m=0,1,2 \f$ 
 * 
 * @param[in]       x          自变量 
 * @param[in,out]   bj0        传入 \f$ J_0(x) \f$, 返回\f$ J_0^{'}(x) \f$
 * @param[in,out]   bj1        传入 \f$ J_1(x) \f$, 返回\f$ J_1^{'}(x) \f$
 * @param[in,out]   bj2        传入 \f$ J_2(x) \f$, 返回\f$ J_2^{'}(x) \f$
 * 
 */
void grt_besselp012(real_t x, real_t *bj0, real_t *bj1, real_t *bj2);

/**
 * 计算 Bessel 尾积分 \f$ H(p,m) = \int_x^\infty t^p J_m(t) dt \f$ 的三个常用组合
 *
 * @param[in]   x   非负下限，零点取连续极限
 * @param[in]   J0  J_0(x)
 * @param[in]   J1  J_1(x)
 * @param[out]  U   -x^2 H(-2,0)
 * @param[out]  V   2x^2 H(-2,1)，不需要时传 NULL
 * @return          H(-1,1)
 */
real_t grt_bessel_tail(real_t x, real_t J0, real_t J1, real_t *U, real_t *V);

/** Bessel 求积的函数下标，两个商在原点取连续极限 */
typedef enum {
    GRT_BESSEL_J0,          ///< J_0(x)
    GRT_BESSEL_J1,          ///< J_1(x)
    GRT_BESSEL_J2,          ///< J_2(x)
    GRT_BESSEL_J1_OVER_X,   ///< J_1(x)/x
    GRT_BESSEL_J2_OVER_X,   ///< J_2(x)/x
    GRT_BESSEL_NFUNC        ///< 权函数个数
} GRT_BESSEL_FUNC;

/** 四次插值积分所需的局部幂矩，矩源乘 k 后最高为五次 */
typedef real_t GRT_BESSEL_QUARTIC[6][GRT_BESSEL_NFUNC];

/**
 * 计算 int_a^b t^p F(kr) dk，t = (2*k-a-b)/(b-a)，p = 0, ..., 5
 * 每行对应一个幂次，列按 GRT_BESSEL_FUNC 排列，已含区间半宽
 *
 * 径向导数在固定 a, b 下计算，r = 0 时取右导数
 *
 * @param[in]   a   非负左端点
 * @param[in]   b   右端点，b > a
 * @param[in]   r   非负震中距
 * @param[out]  M   局部幂矩
 * @param[out]  Mr  幂矩的径向导数，不需要时传 NULL
 */
void grt_bessel_quartic_moments(real_t a, real_t b, real_t r, GRT_BESSEL_QUARTIC M, GRT_BESSEL_QUARTIC Mr);
