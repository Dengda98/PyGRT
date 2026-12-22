/**
 * @file   bessel.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 *                   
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
 * 记 H(p,m) = \int_x^\infty t^p J_m(t) dt，返回 U = -x^2 H(-2,0), V = 2x^2 H(-2,1)
 *
 * @param[in]   x   截止点 Kr
 * @param[in]   J0  J_0(x)
 * @param[in]   J1  J_1(x)
 * @param[out]  U   第一无量纲函数
 * @param[out]  V   第二无量纲函数
 * @return          H(-1,1)，小 x 时直接保留该中间量以免相消
 */
real_t grt_bessel_tail(real_t x, real_t J0, real_t J1, real_t *U, real_t *V);
