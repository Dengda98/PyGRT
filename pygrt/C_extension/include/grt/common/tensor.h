/**
 * @file   tensor.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-24
 *
 *    动态和静态解共用的张量后处理函数
 */

#pragma once

#include "grt/common/const.h"

/**
 * 由位移空间导数计算体应变，即位移散度
 *
 * @param[in]  zZ       竖直分量的竖直导数
 * @param[in]  xX       北向或径向导数 nN 或 rR
 * @param[in]  yY       东向或切向导数 eE 或 tT
 * @param[in]  rot2ZNE  是否使用 ZNE 分量
 * @param[in]  ur       径向位移 (cm)，仅 ZRT 使用
 * @param[in]  dist     震中距 (km)，仅 ZRT 使用
 * @return              体应变
 */
real_t grt_dilatation(real_t zZ, real_t xX, real_t yY, bool rot2ZNE, real_t ur, real_t dist);

/**
 * 由一个采样点的位移和空间导数计算应变张量
 *
 * @param[in]   i        时间采样点或接收点下标
 * @param[in]   dist     震中距 (km)，仅 ZRT 使用
 * @param[in]   rot2ZNE  是否使用 ZNE 分量
 * @param[in]   u        位移 (cm)，下标依次为分量和采样点
 * @param[in]   upar     位移偏导，下标依次为求导方向、分量和采样点
 * @param[out]  res      应变分量 cd 存入 res[d][c][i]，其中 c <= d
 * @return               应变张量的迹，即体应变
 */
real_t grt_strain(
    size_t i, real_t dist, bool rot2ZNE, real_t *const u[3], real_t *const upar[3][3], real_t *const res[3][3]);

/**
 * 由一个采样点的位移和空间导数计算旋转张量
 *
 * @param[in]   i        时间采样点或接收点下标
 * @param[in]   dist     震中距 (km)，仅 ZRT 使用
 * @param[in]   rot2ZNE  是否使用 ZNE 分量
 * @param[in]   u        位移 (cm)，下标依次为分量和采样点
 * @param[in]   upar     位移偏导，下标依次为求导方向、分量和采样点
 * @param[out]  res      旋转分量 cd 存入 res[d][c][i]，其中 c < d
 */
void grt_rotation(
    size_t i, real_t dist, bool rot2ZNE, real_t *const u[3], real_t *const upar[3][3], real_t *const res[3][3]);

/**
 * 将二阶对称张量从直角坐标 ZXY 旋转到柱坐标 ZRT
 *
 * @param[in]      theta  R 轴相对 X 轴的旋转角 (rad)，反向变换时取负值
 * @param[in,out]  A      六个独立分量，顺序为 11, 12, 13, 22, 23, 33
 */
void grt_rot_zxy2zrt_symtensor2odr(real_t theta, real_t A[6]);

/**
 * 根据断层三要素构造 N、E、Z-up 顺序的平面法向和面内切向单位矢量
 * @param[in]  strike  走向，度
 * @param[in]  dip     倾角，度
 * @param[in]  rake    滑动角，度
 * @param[out] nvec    平面法向单位矢量
 * @param[out] tvec    沿滑动角方向的面内切向单位矢量
 */
void grt_fault_plane_vectors(real_t strike, real_t dip, real_t rake, real_t nvec[3], real_t tvec[3]);

/**
 * 将 ZNE 应力张量投影为接收断层面上的法向应力和沿滑动方向的剪应力
 * @param[in]  stress   ZZ、ZN、ZE、NN、NE、EE
 * @param[in]  nvec     N、E、Z 顺序的法向量
 * @param[in]  tvec     N、E、Z 顺序的滑动方向
 * @param[out] sigma_n  法向应力，张为正
 * @param[out] tau_s    滑动方向剪应力
 */
void grt_project_stress_to_fault_plane(const real_t stress[6], const real_t nvec[3], const real_t tvec[3], real_t *sigma_n, real_t *tau_s);

/**
 * 由断层面上的应力投影计算库仑应力变化
 *
 * @param[in]      npts      时间采样点数或接收点数
 * @param[in]      friction  有效摩擦系数
 * @param[in]      sigma_n   法向应力变化，张为正
 * @param[in,out]  tau_s     沿滑动方向的剪应力变化，原位写入库仑应力变化
 */
void grt_coulomb(size_t npts, real_t friction, const real_t *sigma_n, real_t *tau_s);
