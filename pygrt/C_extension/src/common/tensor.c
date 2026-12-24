/**
 * @file   tensor.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-24
 *
 *    动态和静态解共用的张量后处理函数
 */

#include "grt/common/tensor.h"

/**
 * 柱坐标位移基矢变化产生的联络项 u/r
 *
 * @param[in]  u     径向或切向位移 (cm)
 * @param[in]  du    对应位移的径向导数
 * @param[in]  dist  震中距 (km)
 * @return           轴线上取径向导数，与合成时的方位偏导有限部分配套
 */
static real_t u_over_r(real_t u, real_t du, real_t dist)
{
    return GRT_IS_ZERO(dist) ? du : u / dist * 1e-5;
}

real_t grt_dilatation(real_t zZ, real_t xX, real_t yY, bool rot2ZNE, real_t ur, real_t dist)
{
    if(!rot2ZNE) {
        yY += u_over_r(ur, xX, dist);
    }
    return zZ + xX + yY;
}

real_t grt_strain(
    size_t i, real_t dist, bool rot2ZNE, real_t *const u[3], real_t *const upar[3][3], real_t *const res[3][3])
{
    // 位移梯度的对称部分，只保存六个独立分量
    for(int c = 0; c < GRT_CHANNEL_NUM; ++c) {
        for(int d = c; d < GRT_CHANNEL_NUM; ++d) {
            res[d][c][i] = 0.5 * (upar[d][c][i] + upar[c][d][i]);
        }
    }

    // ZRT 下的 RT 和 TT 分量还需补上联络项
    if(!rot2ZNE) {
        res[2][1][i] -= 0.5 * u_over_r(u[2][i], upar[1][2][i], dist);
        res[2][2][i] += u_over_r(u[1][i], upar[1][1][i], dist);
    }
    return res[0][0][i] + res[1][1][i] + res[2][2][i];
}

void grt_rotation(
    size_t i, real_t dist, bool rot2ZNE, real_t *const u[3], real_t *const upar[3][3], real_t *const res[3][3])
{
    // 位移梯度的反对称部分，只保存三个独立分量
    for(int c = 0; c < GRT_CHANNEL_NUM; ++c) {
        for(int d = c + 1; d < GRT_CHANNEL_NUM; ++d) {
            res[d][c][i] = 0.5 * (upar[d][c][i] - upar[c][d][i]);
        }
    }
    if(!rot2ZNE) {
        res[2][1][i] -= 0.5 * u_over_r(u[2][i], upar[1][2][i], dist);
    }
}

void grt_rot_zxy2zrt_symtensor2odr(real_t theta, real_t A[6])
{
    // 绕 Z 轴旋转，ZZ 分量保持不变
    real_t zx = A[1], zy = A[2];
    real_t xx = A[3], xy = A[4], yy = A[5];
    real_t st = sin(theta);
    real_t ct = cos(theta);
    real_t sst = st * st;
    real_t cct = ct * ct;
    real_t sct = st * ct;

    A[1] =  zx * ct + zy * st;
    A[2] = -zx * st + zy * ct;
    A[3] = xx * cct + yy * sst + 2.0 * xy * sct;
    A[4] = (yy - xx) * sct + xy * (cct - sst);
    A[5] = xx * sst + yy * cct - 2.0 * xy * sct;
}

void grt_fault_plane_vectors(const real_t strike, const real_t dip, const real_t rake, real_t nvec[3], real_t tvec[3])
{
    // 角度转为弧度后，按 N、E、Z-up 顺序构造平面法向和面内切向单位矢量
    real_t stk = DEG1 * fmod(strike, 360.0);
    real_t dipp = DEG1 * dip;
    real_t rak = DEG1 * rake;

    real_t sdip = sin(dipp);
    real_t cdip = cos(dipp);
    real_t sstk = sin(stk);
    real_t cstk = cos(stk);
    real_t srak = sin(rak);
    real_t crak = cos(rak);

    // 矢量顺序为 N、E、Z
    nvec[0] = -sstk * sdip;
    nvec[1] = cstk * sdip;
    nvec[2] = cdip;

    tvec[0] = crak * cstk + srak * cdip * sstk;
    tvec[1] = crak * sstk - srak * cdip * cstk;
    tvec[2] = srak * sdip;
}

void grt_project_stress_to_fault_plane(const real_t stress[6], const real_t nvec[3], const real_t tvec[3], real_t *sigma_n, real_t *tau_s)
{
    // stress 顺序为 ZZ、ZN、ZE、NN、NE、EE，矢量顺序为 N、E、Z
    real_t traction[3];

    // 先计算法向量上的牵引力，再分别取法向和 rake 方向分量
    traction[0] = stress[3] * nvec[0] + stress[4] * nvec[1] + stress[1] * nvec[2];
    traction[1] = stress[4] * nvec[0] + stress[5] * nvec[1] + stress[2] * nvec[2];
    traction[2] = stress[1] * nvec[0] + stress[2] * nvec[1] + stress[0] * nvec[2];

    *sigma_n = traction[0] * nvec[0] + traction[1] * nvec[1] + traction[2] * nvec[2];

    // 剪应力沿接收断层滑动方向投影，正负由 rake 方向决定
    *tau_s = traction[0] * tvec[0] + traction[1] * tvec[1] + traction[2] * tvec[2];
}

void grt_coulomb(size_t npts, real_t friction, const real_t *sigma_n, real_t *tau_s)
{
    for(size_t i = 0; i < npts; ++i) {
        tau_s[i] += friction * sigma_n[i];
    }
}
