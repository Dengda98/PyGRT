/**
 * @file   layer.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 以下代码实现的是 P-SV 波和 SH 波的反射透射系数矩阵 ，参考：
 * 
 *         1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.  
 *         2. Yao Z. X. and D. G. Harkrider. 1983. A generalized refelection-transmission coefficient 
 *               matrix and discrete wavenumber method for synthetic seismograms. BSSA. 73(6). 1685-1699
 *            
 */

#pragma once

#include "grt/common/model.h"
#include "grt/common/const.h"
#include "grt/common/RT_matrix.h"

/** z 轴向下，单向位移的深度导数在上行时取正号 */
typedef enum { WAVE_DOWN = -1, WAVE_UP = 1 } WAVE_DIR;

/**
 * 固体 P-SV 波的单向阻抗，牵引按 (tau,sigma) 排列
 * @param[in]  mstat  模型状态
 * @param[in]  iy     层号
 * @param[in]  s      传播方向
 * @param[out] Z      单向阻抗矩阵
 */
void grt_get_layer_impedance_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, cplx_t Z[2][2]);

/**
 * 固体 SH 波的单向阻抗
 * @param[in] mstat  模型状态
 * @param[in] iy     层号
 * @param[in] s      传播方向
 */
cplx_t grt_get_layer_impedance_SH(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s);

/**
 * 固体 P-SV 波的位移深度导数矩阵
 * @param[in]  mstat  模型状态
 * @param[in]  iy     层号
 * @param[in]  s      传播方向
 * @param[out] L      位移深度导数矩阵
 */
void grt_get_layer_depth_derivative_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, cplx_t L[2][2]);

/**
 * 固体 SH 波的位移深度导数系数
 * @param[in] mstat  模型状态
 * @param[in] iy     层号
 * @param[in] s      传播方向
 */
cplx_t grt_get_layer_depth_derivative_SH(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s);

/**
 * 构造 P-SV 波的单向时延矩阵
 * @param[in]  mstat  模型状态
 * @param[in]  iy     层号
 * @param[in]  h      传播距离
 * @param[out] U      上行时延，可为空
 * @param[out] D      下行时延，可为空
 */
void grt_get_layer_delay_PSV(const MODEL1D_STATE *mstat, size_t iy, real_t h, cplx_t U[2][2], cplx_t D[2][2]);

/**
 * SH 波的单向时延，液体中没有 SH 波
 * @param[in] mstat  模型状态
 * @param[in] iy     层号
 * @param[in] h      传播距离
 */
cplx_t grt_get_layer_delay_SH(const MODEL1D_STATE *mstat, size_t iy, real_t h);

/**
 * 固体 P-SV 波时延矩阵中指数差商的系数矩阵
 * @param[in]  mstat  模型状态
 * @param[in]  iy     层号
 * @param[in]  s      传播方向
 * @param[out] B      指数差商的系数矩阵
 */
void grt_get_layer_delay_coef_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, cplx_t B[2][2]);

/**
 * 将单位 P 和 SV 波势入射转换为本层的上行振幅
 * @param[in]  mstat  模型状态
 * @param[in]  iy     入射层号
 * @param[out] M      两列分别对应 P 和 SV 波入射
 */
void grt_get_layer_incident_PSV(const MODEL1D_STATE *mstat, size_t iy, cplx_t M[2][2]);

/**
 * 计算 P-SV 波的单向接收矩阵
 * @param[in]  mstat  模型状态
 * @param[in]  iy     层号
 * @param[in]  s      传播方向
 * @param[in]  deriv  是否需要深度导数
 * @param[out] M      位移或位移深度导数的接收矩阵
 */
void grt_get_layer_receiver_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, bool deriv, cplx_t M[2][2]);

/**
 * 计算 SH 波的单向接收系数
 * @param[in]  mstat  模型状态
 * @param[in]  iy     层号
 * @param[in]  s      传播方向
 * @param[in]  deriv  是否需要深度导数
 * @return 位移或位移深度导数的接收系数，液体中为零
 */
cplx_t grt_get_layer_receiver_SH(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR s, bool deriv);

/**
 * 由同一深度的上下行波恢复 P-SV 物理场
 * @param[in]  mstat  模型状态
 * @param[in]  iy     层号
 * @param[in]  up     上行波
 * @param[in]  down   下行波
 * @param[out] state  (q,w,sigma,tau)
 * @param[out] dz     (q',w')，可为空
 */
void grt_get_layer_field_PSV(const MODEL1D_STATE *mstat, size_t iy, const cplx_t up[2], const cplx_t down[2], cplx_t state[4], cplx_t dz[2]);

/**
 * 由同一深度的上下行位移恢复 SH 物理场
 * @param[in]  mstat  模型状态
 * @param[in]  iy     层号
 * @param[in]  up     上行位移
 * @param[in]  down   下行位移
 * @param[out] state  (v,tau_L)
 * @param[out] dz     位移深度导数，可为空
 */
void grt_get_layer_field_SH(const MODEL1D_STATE *mstat, size_t iy, cplx_t up, cplx_t down, cplx_t state[2], cplx_t *dz);

/**
 * 计算 P-SV 波在自由或刚性边界的反射矩阵，不含时延
 * @param[in]  mstat     模型状态
 * @param[in]  iy        层号
 * @param[in]  incident  入射方向
 * @param[in]  bound     边界类型，取 GRT_BOUND_FREE 或 GRT_BOUND_RIGID
 * @param[out] R         反射矩阵
 */
void grt_get_layer_reflection_PSV(const MODEL1D_STATE *mstat, size_t iy, WAVE_DIR incident, GRT_BOUND_TYPE bound, cplx_t R[2][2]);

/**
 * 计算 SH 波在自由或刚性边界的反射系数，不含时延
 * @param[in]  mstat  模型状态
 * @param[in]  iy     层号
 * @param[in]  bound  边界类型，取 GRT_BOUND_FREE 或 GRT_BOUND_RIGID
 * @return 与入射方向无关的反射系数，液体中为零
 */
cplx_t grt_get_layer_reflection_SH(const MODEL1D_STATE *mstat, size_t iy, GRT_BOUND_TYPE bound);

/** 计算不同边界条件下顶界面的反射系数RU，其中自由表面的公式见(5.3.10-14)
 * 
 * @param[in,out]     mstat          模型结构体指针，结果保存在 M_top
 * 
 */
void grt_topbound_RU_PSV(MODEL1D_STATE *mstat);
void grt_topbound_RU_SH(MODEL1D_STATE *mstat);

/**
 * 计算不同边界条件下底界面的反射系数RD，其中自由表面的公式见(5.3.10-14) 
 * 
 * @param[in,out]     mstat          模型结构体指针，结果保存在 M_bot
 * 
 */
void grt_botbound_RD_PSV(MODEL1D_STATE *mstat);
void grt_botbound_RD_SH(MODEL1D_STATE *mstat);


/**
 * 计算接收点位置的 P-SV 波接收矩阵，将波场转为位移，公式(5.2.19) + (5.7.7,25)
 * 
 * @param[in,out]     mstat           模型结构体指针，结果保存在 R_EV
 * 
 */
void grt_wave2qwv_REV_PSV(MODEL1D_STATE *mstat);

/**
 * 计算接收点位置的 SH 波接收矩阵，将波场转为位移，公式(5.2.21-22) + (5.7.7,25)
 * 
 * @param[in,out]     mstat           模型结构体指针，结果保存在 R_EVL
 * 
 */
void grt_wave2qwv_REV_SH(MODEL1D_STATE *mstat);


/**
 * 计算接收点位置的ui_z的 P-SV 波接收矩阵，即将波场转为ui_z。
 * 公式本质是推导ui_z关于q_m, w_m, v_m的连接矩阵（就是应力推导过程的一部分）
 * 
 * @param[in,out]     mstat           模型结构体指针，结果保存在 uiz_R_EV
 * 
 */
void grt_wave2qwv_z_REV_PSV(MODEL1D_STATE *mstat);


/**
 * 计算接收点位置的ui_z的 SH 波接收矩阵，即将波场转为ui_z。
 * 公式本质是推导ui_z关于q_m, w_m, v_m的连接矩阵（就是应力推导过程的一部分）
 * 
 * @param[in,out]     mstat           模型结构体指针，结果保存在 uiz_R_EVL
 * 
 */
void grt_wave2qwv_z_REV_SH(MODEL1D_STATE *mstat);


/**
 * 计算界面的 P-SV 波反射透射系数 RD/RU/TD/TU
 * 同时适用于固体单向位移和液体 P 势，不含层内时延
 *
 * @param[in]      mstat         模型结构体指针
 * @param[in]      iy            层位索引
 * @param[out]     M             R/T矩阵
 * 
 */
void grt_RT_matrix_PSV(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);


/**
 * 计算界面的 SH 波反射透射系数 RDL/RUL/TDL/TUL,
 * 根据公式(5.4.29)计算系数   
 * 
 * @param[in]      mstat         模型结构体指针
 * @param[in]      iy            层位索引
 * @param[out]     M             R/T矩阵
 * 
 */
void grt_RT_matrix_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);

/** 液-液 界面 */
void grt_RT_matrix_ll_PSV(const MODEL1D_STATE *mstat, size_t iy, RT_MATRIX *M);

/** 液-液 界面 */
void grt_RT_matrix_ll_SH(RT_MATRIX *M);

/** 液-固 界面 */
void grt_RT_matrix_ls_PSV(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);
/** Qout * RT = Qin */
void grt_RT_mat3x3_ls_PSV(const MODEL1D_STATE *mstat, const size_t iy, cplx_t RT[3][3]);
void grt_Q_mat3x3_ls_PSV(const MODEL1D_STATE *mstat, const size_t iy, cplx_t Min[3][3], cplx_t Mout[3][3]);

/** 液-固 界面 */
void grt_RT_matrix_ls_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);

/** 固-固 界面 */
void grt_RT_matrix_ss_PSV(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);

/** 固-固 界面 */
void grt_RT_matrix_ss_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);

/**
 * 为 R/T 矩阵添加时间延迟因子
 * 
 * @param[in]      mstat         模型结构体指针
 * @param[in]      iy            层位索引
 * @param[out]     M             R/T矩阵    
 * 
 */
void grt_delay_RT_matrix(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);
void grt_delay_RT_matrix_PSV(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);
void grt_delay_RT_matrix_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);

/**
 * 为虚拟层的广义 R/T 矩阵添加时间延迟因子
 * 
 * @param[in]      mstat         模型结构体指针
 * @param[in]      iy            层位索引
 * @param[out]     M             R/T矩阵    
 * 
 */
void grt_delay_GRT_matrix(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M);
