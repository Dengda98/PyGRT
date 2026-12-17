/**
 * @file   kernel.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 * 
 *    动态或静态下计算核函数
 * 
 */

#include <stdbool.h>
#include <string.h>

#include "grt/common/RT_matrix.h"
#include "grt/common/matrix.h"
#include "grt/integral/kernel.h"
#include "grt/static/static_source.h"

// 对外接口仍计算全部波型，大慢度近似内部按需单独递推
typedef enum {
    KERNEL_ALL,
    KERNEL_PSV_ONLY,
    KERNEL_SH_ONLY,
} KERNEL_WAVES;

// 全波计算沿用合并递推，单独计算时只递推所需的矩阵或标量
typedef void (*RecursionFunc)(const RT_MATRIX *, const RT_MATRIX *, RT_MATRIX *);
static const struct {
    RecursionFunc RT;   ///< 层间反射透射
    RecursionFunc RU;   ///< 上行反射
    RecursionFunc RD;   ///< 下行反射
} recursion[] = {
    [KERNEL_ALL]      = {grt_recursion_RT_matrix,     grt_recursion_RU,     grt_recursion_RD},
    [KERNEL_PSV_ONLY] = {grt_recursion_RT_matrix_PSV, grt_recursion_RU_PSV, grt_recursion_RD_PSV},
    [KERNEL_SH_ONLY]  = {grt_recursion_RT_matrix_SH,  grt_recursion_RU_SH,  grt_recursion_RD_SH},
};

/**
 * 最终公式(5.7.12,13,26,27)简化为 (P-SV波) :
 * + 当台站在震源上方时：
 * 
 * \f[ 
 * \begin{pmatrix} q_m \\ w_m  \end{pmatrix} = \mathbf{R_1} 
 * \left[ 
 * \mathbf{R_2} \begin{pmatrix}  P_m^+ \\ SV_m^+  \end{pmatrix}
 * + \begin{pmatrix}  P_m^- \\ SV_m^- \end{pmatrix}
 * \right]
 * \f]
 * 
 * + 当台站在震源下方时：
 * 
 * \f[
 * \begin{pmatrix} q_m \\ w_m  \end{pmatrix} = \mathbf{R_1}
 * \left[
 * \begin{pmatrix} P_m^+ \\ SV_m^+ \end{pmatrix}
 * + \mathbf{R_2} \begin{pmatrix} P_m^- \\ SV_m^- \end{pmatrix}
 * \right]
 * \f]
 * 
 * @param[in]     ircvup        接收层是否浅于震源层
 * @param[in]     R1            P-SV波，\f$\mathbf{R_1}\f$矩阵
 * @param[in]     R2            P-SV波，\f$\mathbf{R_2}\f$矩阵
 * @param[in]     coefD         下行震源系数
 * @param[in]     coefU         上行震源系数
 * @param[out]    QWV           台站位置的 q_m 和 w_m
 */
static inline void grt_construct_qw(
    bool ircvup, const cplx_t R1[2][2], const cplx_t R2[2][2],
    const cplxChnlGrid coefD, const cplxChnlGrid coefU, cplxChnlGrid QWV)
{
    // 先将背向接收点的波反射，再与朝向接收点的波叠加
    const cplx_t (*away)[GRT_CHANNEL_NUM], (*toward)[GRT_CHANNEL_NUM];
    if(ircvup){
        away = coefD;
        toward = coefU;
    } else {
        away = coefU;
        toward = coefD;
    }
    for(int i = 0; i < GRT_SRC_M_NUM; ++i){
        grt_cmat2x1_mul(R2, away[i], QWV[i]);
        QWV[i][0] += toward[i][0];
        QWV[i][1] += toward[i][1];
        grt_cmat2x1_mul(R1, QWV[i], QWV[i]);
    }
}


/**
 * 按照与 grt_construct_qw 相同的传播关系计算 SH 波，反射和透射系数均为标量
 *
 * @param[in]     ircvup        接收层是否浅于震源层
 * @param[in]     R1            SH 波从震源到接收点的传播系数
 * @param[in]     R2            SH 波在震源背向接收点一侧的反射系数
 * @param[in]     coefD         下行震源系数
 * @param[in]     coefU         上行震源系数
 * @param[out]    QWV           台站位置的 v_m
 */
static inline void grt_construct_v(
    bool ircvup, const cplx_t R1, const cplx_t R2,
    const cplxChnlGrid coefD, const cplxChnlGrid coefU, cplxChnlGrid QWV)
{
    for(int i = 0; i < GRT_SRC_M_NUM; ++i){
        cplx_t src = ircvup ? R2*coefD[i][2] + coefU[i][2] : coefD[i][2] + R2*coefU[i][2];
        QWV[i][2] = R1 * src;
    }
}


// ================ 动态解 =====================
#define __DYNAMIC_KERNEL__ 
    #include "kernel_template.c_"
#undef __DYNAMIC_KERNEL__

// ================ 静态解 =====================
#define __STATIC_KERNEL__ 
    #include "kernel_template.c_"
#undef __STATIC_KERNEL__


// ================ 动态解在 k=0 处的一阶展开 =====================
void grt_kernel_k0(MODEL1D_STATE *mstat, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_uiz, cplxChnlGrid QWVz1)
{
    // 含测度的动态核为 k*H(k)*S(k)，在 k=0 处的斜率只需计算 H(0)*S(0)
    memset(QWV0, 0, sizeof(cplxChnlGrid));
    grt_GRT_matrix(mstat, 0.0);
    grt_build_QWV_for_waves(mstat, QWV1, calc_uiz, QWVz1, KERNEL_ALL, true);
}


// ================ 全固体静态解在 k=0 处的状态传播矩阵展开 =====================
/*
 * ========================== 静态位移和牵引力 ===========================
 *
 * z 向下为正，取第 m 阶柱面谐矢量 (B_m, P_m, i*C_m)，省略方向因子和公共系数 1/(4*pi*mu_src)
 * 沿用 static_layer.c 的位移核顺序，按同一组基矢排列法向为 +z 的水平面上的牵引力
 *
 *     位移    = q_m     * B_m + w_m       * P_m + v_m     * i*C_m
 *     牵引力  = tau_Rm  * B_m + sigma_Rm  * P_m + tau_Lm  * i*C_m
 *
 * q_m, w_m 分别为 P-SV 的水平和垂直位移系数，v_m 为 SH 的水平位移系数
 * tau_Rm, sigma_Rm 分别为 P-SV 的剪应力和正应力系数，tau_Lm 为 SH 的剪应力系数
 * 这里按位移配对应力，故 tau_Rm 在 sigma_Rm 之前，与 R/T 推导中 D 矩阵的应力行顺序相反
 *
 * 省略下标 m，记 M = lambda + 2*mu，由应力和位移的关系有
 *
 *     tau_R = mu*(dq/dz + k*w),    sigma_R = M*dw/dz - lambda*k*q,    tau_L = mu*dv/dz
 *
 * 先从应力中提出 k，再将积分测度 k 乘入整个状态向量，与 DWM 的 QWV0, QWV1 约定一致
 *
 *     y = [u, t]^T = k * [q, w, v, tau_R/k, sigma_R/k, tau_L/k]^T
 *     u = k * [q, w, v]^T,    t = [tau_R, sigma_R, tau_L]^T
 *
 * 上式前三个分量的深度导数由本构关系给出，后三个由静力平衡 div(sigma) = 0 给出
 * 在无源均匀层内，令 a = lambda/M, b = 4*mu*(lambda + mu)/M，则
 *
 *     dy/dz = k*A*y
 *
 *              Q    W    V    TAU_R  SIGMA_R  TAU_L
 *         [    0   -1    0     1/mu      0       0  ]  Q
 *         [    a    0    0       0      1/M      0  ]  W
 *     A = [    0    0    0       0       0     1/mu ]  V
 *         [    b    0    0       0      -a       0  ]  TAU_R
 *         [    0    0    0       1       0       0  ]  SIGMA_R
 *         [    0    0   mu       0       0       0  ]  TAU_L
 *
 * ======================= k=0 处的位移和深度导数 =======================
 *
 * 令 y(k,z) = y0(z) + k*y1(z) + O(k^2)，代入上式，比较 k 的零次项和一次项
 *
 *     dy0/dz = 0,    dy1/dz = A*y0
 *
 * 由于固体界面两侧位移和牵引力连续，震源每一侧的 y0 各为常量
 * 沿 +z 穿过不含震源的多层时，厚度为 h_i 的第 i 层贡献 h_i*A_i
 *
 *     T(k) = prod_i exp(k*h_i*A_i) = I + k*T1 + O(k^2),    T1 = sum_i h_i*A_i
 *     y1(z2) - y1(z1) = T1*y0,    z2 > z1
 *
 * 若震源处下侧减上侧的跳跃为 J0 + k*J1，则整个模型底面减顶面的状态差为
 *
 *     y0_bot - y0_top = J0
 *     y1_bot - y1_top = J1 + T1_above*y0_top + T1_below*y0_bot
 *
 * 用边界条件依次解出零阶和一阶状态，再从与接收点同侧的边界传播到接收点
 * 下行取加号，上行取减号，记 [ ]_u 为取前三个分量
 *
 *     QWV0  = u(0,zr)             = [y0]_u
 *     QWV1  = du/dk(0,zr)         = [y1_boundary +/- T1_rcv*y0]_u
 *     QWVz1 = d/dk (du/dz)(0,zr)  = [A_rcv*y0]_u
 *
 * 最后一式直接来自 du/dz = k*[A*y]_u，故深度导数核的常数项为零，也无需对接收矩阵求导
 * 这与 static_layer.c 中 grt_static_wave2qwv_z_REV_PSV 和 grt_static_wave2qwv_z_REV_SH 的公共因子 k 一致
 */
enum {Q, W, V, TAU_R, SIGMA_R, TAU_L};


/**
 * 按上式累加 h*A，只写非零元
 *
 * @param[in]      mstat  静态模型状态
 * @param[in]      i      层位
 * @param[in]      h      层厚，取 1 时得到局部矩阵 A
 * @param[in,out]  T1     传播矩阵的一阶系数
 */
static void add_layer(const MODEL1D_STATE *mstat, size_t i, real_t h, real_t T1[6][6])
{
    real_t mu = creal(mstat->mu[i]);
    real_t lambda = creal(mstat->lambda[i]);
    real_t M = lambda + 2.0*mu;

    T1[Q][W]           -= h;
    T1[Q][TAU_R]       += h/mu;
    T1[W][Q]           += h*lambda/M;
    T1[W][SIGMA_R]     += h/M;
    T1[V][TAU_L]       += h/mu;
    T1[TAU_R][Q]       += 4.0*h*mu*(lambda + mu)/M;
    T1[TAU_R][SIGMA_R] -= h*lambda/M;
    T1[SIGMA_R][TAU_R] += h;
    T1[TAU_L][V]       += h*mu;
}


/**
 * 按 A 的非零元累加矩阵与状态向量的乘积
 *
 * @param[in]      A   局部矩阵 A 或逐层累加的 T1
 * @param[in]      y0  零阶状态
 * @param[in,out]  dy  待累加的状态差或深度导数
 */
static void add_product(const real_t A[6][6], const real_t y0[6], real_t dy[6])
{
    dy[Q]       += A[Q][TAU_R]*y0[TAU_R]     + A[Q][W]*y0[W];
    dy[W]       += A[W][SIGMA_R]*y0[SIGMA_R] + A[W][Q]*y0[Q];
    dy[V]       += A[V][TAU_L]*y0[TAU_L];
    dy[TAU_R]   += A[TAU_R][Q]*y0[Q]         + A[TAU_R][SIGMA_R]*y0[SIGMA_R];
    dy[SIGMA_R] += A[SIGMA_R][TAU_R]*y0[TAU_R];
    dy[TAU_L]   += A[TAU_L][V]*y0[V];
}


/**
 * 边界条件 t = Z*u，自由面取零矩阵，半空间取向外衰减的解，刚性面单独处理
 *
 * @param[in]   mstat  静态模型状态
 * @param[in]   top    是否为上边界
 * @param[out]  Z      边界阻抗矩阵
 */
static void impedance(const MODEL1D_STATE *mstat, bool top, real_t Z[3][3])
{
    const MODEL1D *mod = mstat->mod1d;
    memset(Z, 0, 9*sizeof(real_t));
    if((top ? mod->topbound : mod->botbound) == GRT_BOUND_HALFSPACE){
        size_t i = top ? 0 : mod->n - 1;
        real_t mu = creal(mstat->mu[i]);
        real_t delta = creal(mstat->delta[i]);
        Z[V][V] = top ? mu : -mu;
        Z[Q][Q] = Z[W][W] = Z[V][V]*(1.0 + delta);
        Z[Q][W] = Z[W][Q] = mu*(1.0 - delta);
    }
}


/**
 * 两端均非刚性时，由 t = Z*u 和两端状态差解出顶面状态，零阶和一阶共用
 *
 * @param[in]   top  上边界阻抗
 * @param[in]   bot  下边界阻抗
 * @param[in]   dy   底面减顶面的状态差
 * @param[out]  y    顶面状态
 */
static void solve_top(const real_t top[3][3], const real_t bot[3][3], const real_t dy[6], real_t y[6])
{
    // (Z_top - Z_bot)*u_top = Z_bot*du - dt，P-SV 为对称的 2x2 方程，SH 独立
    real_t a = top[Q][Q] - bot[Q][Q];
    real_t b = top[Q][W] - bot[Q][W];
    real_t x = bot[Q][Q]*dy[Q] + bot[Q][W]*dy[W] - dy[TAU_R];
    real_t z = bot[W][Q]*dy[Q] + bot[W][W]*dy[W] - dy[SIGMA_R];
    real_t det = (a - b)*(a + b);
    y[Q] = (a*x - b*z)/det;
    y[W] = (a*z - b*x)/det;
    y[V] = (bot[V][V]*dy[V] - dy[TAU_L])/(top[V][V] - bot[V][V]);

    y[TAU_R]   = top[Q][Q]*y[Q] + top[Q][W]*y[W];
    y[SIGMA_R] = top[W][Q]*y[Q] + top[W][W]*y[W];
    y[TAU_L]   = top[V][V]*y[V];
}


/**
 * 震源跳跃为下行波状态减上行波状态，D 和 U 均按 (P, SV, SH) 排列
 * 记 delta = (lambda + mu)/(lambda + 3*mu)，由静态接收矩阵和本构关系得到震源处的下行波状态
 *
 *     u = (P - SV, -P - SV, SH)
 *     t = mu*(-2*(P - delta*SV), 2*(P + delta*SV), -SH)
 *
 * 上行波的垂直位移和两项剪应力反号，矩源还需整体乘 k，因此将其跳跃写入 J1
 *
 * @param[in]   mstat  静态模型状态
 * @param[in]   D      下行震源系数
 * @param[in]   U      上行震源系数
 * @param[out]  J      单力源的 J0 或矩源的 J1
 */
static void source_jump(const MODEL1D_STATE *mstat, const cplx_t D[3], const cplx_t U[3], real_t J[6])
{
    size_t isrc = mstat->mod1d->isrc;
    real_t mu = creal(mstat->mu[isrc]);
    real_t delta = creal(mstat->delta[isrc]);
    real_t p = creal(D[0] + U[0]);
    real_t s = creal(D[1] + U[1]);
    real_t dp = creal(D[0] - U[0]);
    real_t ds = creal(D[1] - U[1]);

    J[Q]       = dp - ds;
    J[W]       = -p - s;
    J[V]       = creal(D[2] - U[2]);
    J[TAU_R]   = -2.0*mu*(p - delta*s);
    J[SIGMA_R] =  2.0*mu*(dp + delta*ds);
    J[TAU_L]   = -mu*creal(D[2] + U[2]);
}


void grt_static_kernel_k0(const MODEL1D_STATE *mstat, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_uiz, cplxChnlGrid QWVz1)
{
    const MODEL1D *mod = mstat->mod1d;
    if(mod->topbound == GRT_BOUND_FREE && mod->botbound == GRT_BOUND_FREE){
        GRTRaiseError("The static force response is singular at k=0 with two free boundaries.");
    }
    bool rigid_top = mod->topbound == GRT_BOUND_RIGID;
    bool rigid_bot = mod->botbound == GRT_BOUND_RIGID;
    bool fixed = grt_is_rigid_receiver(mod);
    bool surface = mod->topbound == GRT_BOUND_FREE && GRT_SAME_DEPTH(mod->depsrc, 0.0) && GRT_SAME_DEPTH(mod->deprcv, 0.0);
    real_t Z_top[3][3], Z_bot[3][3];
    impedance(mstat, true,  Z_top);
    impedance(mstat, false, Z_bot);

    // 从顶、底两端分别累加到震源，经过接收点时保存该段的 T1，传播方向的符号在最后计入
    real_t T1_above[6][6] = {0}, T1_below[6][6] = {0}, T1_rcv[6][6] = {0}, A_rcv[6][6] = {0};
    for(size_t i = 0; i < mod->isrc; ++i){
        add_layer(mstat, i, mod->Thk[i], T1_above);
        if(i + 1 == mod->ircv){
            memcpy(T1_rcv, T1_above, sizeof(T1_rcv));
        }
    }
    for(size_t i = mod->n - 1; i > mod->isrc; --i){
        add_layer(mstat, i - 1, mod->Thk[i - 1], T1_below);
        if(i - 1 == mod->ircv){
            memcpy(T1_rcv, T1_below, sizeof(T1_rcv));
        }
    }
    if(calc_uiz){
        add_layer(mstat, mod->ircv, 1.0, A_rcv);
    }

    memset(QWV0, 0, sizeof(cplxChnlGrid));
    memset(QWV1, 0, sizeof(cplxChnlGrid));
    if(calc_uiz){
        memset(QWVz1, 0, sizeof(cplxChnlGrid));
    }
    cplxChnlGrid D, U;
    grt_static_source_coef(mstat, D, U);
    for(int im = 0; im < GRT_SRC_M_NUM; ++im){
        if(surface && im == GRT_SRC_M_DS_INDEX){
            continue;
        }

        // 单力源已在震源系数中约去测度 k，只有零阶应力跳跃，矩源乘 k 后只贡献一阶跳跃
        bool force = GRT_SRC_M_INDEX_IS_FORCE(im);
        real_t J0[6] = {0}, J1[6] = {0};
        source_jump(mstat, D[im], U[im], force ? J0 : J1);

        // 零阶位移连续，若有刚性边界则位移处处为零，非刚性端的应力也为零
        real_t y0_top[6] = {0}, y0_bot[6] = {0};
        if(rigid_top && rigid_bot){
            // 双刚性时还需用两端一阶位移差为零，即 C_top*t_top + C_bot*t_bot + J1_u = 0
            for(int c = 0; c < 3; ++c){
                int t = TAU_R + c;
                real_t Ct = T1_above[c][t];
                real_t Cb = T1_below[c][t];
                y0_top[t] = (-J1[c] - Cb*J0[t])/(Ct + Cb);
                y0_bot[t] = (-J1[c] + Ct*J0[t])/(Ct + Cb);
            }
        } else if(force){
            if(rigid_top){
                for(int t = TAU_R; t <= TAU_L; ++t){
                    y0_top[t] = -J0[t];
                }
            } else if(!rigid_bot){
                solve_top(Z_top, Z_bot, J0, y0_top);
            }
            for(int i = 0; i < 6; ++i){
                y0_bot[i] = y0_top[i] + J0[i];
            }
        }

        // 刚性边界上的位移恒为零，仍保留深度导数
        const real_t *y0 = mod->ircvup ? y0_top : y0_bot;
        if(calc_uiz){
            real_t dz[6] = {0};
            add_product(A_rcv, y0, dz);
            for(int c = 0; c < 3; ++c){
                QWVz1[im][c] = dz[c];
            }
        }
        if(fixed){
            continue;
        }

        // 一阶状态差由震源跳跃和两侧的传播项组成
        real_t dy1[6], y1_top[6] = {0};
        memcpy(dy1, J1, sizeof(dy1));
        add_product(T1_above, y0_top, dy1);
        add_product(T1_below, y0_bot, dy1);
        if(!rigid_top && !rigid_bot){
            solve_top(Z_top, Z_bot, dy1, y1_top);
        } else if(!rigid_top){
            for(int c = 0; c < 3; ++c){
                y1_top[c] = -dy1[c];
            }
        }

        // 接收点与震源同深时，ircvup 为真，沿用静态 R/T 核在震源上侧取值的约定
        real_t dr[6] = {0};
        add_product(T1_rcv, y0, dr);
        for(int c = 0; c < 3; ++c){
            real_t u1_top = y1_top[c];
            real_t u1_bot = rigid_bot ? 0.0 : u1_top + dy1[c];
            QWV0[im][c] = y0[c];
            QWV1[im][c] = mod->ircvup ? u1_top + dr[c] : u1_bot - dr[c];
        }
    }
}
// ====================================================================================
// ====================================================================================
// ====================================================================================




// ================ 动态解的大慢度近似 =====================
void grt_stable_kernel(MODEL1D_STATE *mstat, cplx_t k, cplxChnlGrid QWV, bool calc_uiz, cplxChnlGrid QWV_uiz)
{
    const MODEL1D *model = mstat->mod1d;
    const cplx_t omega = mstat->omega;
    if(!grt_supports_large_p(model) || creal(k) <= 0.0 || cimag(k) != 0.0 || omega == 0.0){
        grt_kernel(mstat, k, QWV, calc_uiz, QWV_uiz);
        return;
    }

    // 慢度 |p| 在 p0 以下使用动态解，在 p0 到 2*p0 之间平滑过渡，之后使用大慢度近似
    real_t p = creal(k) / cabs(omega);
    real_t p0 = GRT_MAX(5.0 / model->minV, 60.0 / model->maxV);
    if(p <= p0){
        grt_kernel(mstat, k, QWV, calc_uiz, QWV_uiz);
        return;
    }

    // 固定目标频率的复模量，仅对 P-SV 计算辅助频率下的动态解和静态解
    cplxChnlGrid aux, aux_z, stat, stat_z;
    real_t ratio = p0 / p;
    mstat->omega = omega / ratio;
    grt_kernel_for_waves(mstat, k, aux, calc_uiz, aux_z, KERNEL_PSV_ONLY);
    mstat->omega = omega;
    grt_static_kernel_for_waves(mstat, k, stat, calc_uiz, stat_z, KERNEL_PSV_ONLY);

    // SH 始终使用目标频率下的动态解，只有过渡区还需要直接计算 P-SV
    bool transition = p < 2.0*p0;
    KERNEL_WAVES waves = transition ? KERNEL_ALL : KERNEL_SH_ONLY;
    grt_kernel_for_waves(mstat, k, QWV, calc_uiz, QWV_uiz, waves);

    // 在 1/|p| 上做五次平滑插值，端点处一、二阶导数均为零
    real_t w = 1.0;
    if(transition){
        real_t t = 2.0*(1.0 - ratio);
        w = t*t*t*(10.0 + t*(-15.0 + 6.0*t));
    }

    // 物理核 G = (1-r)*G_static + r*G(omega0)，r = (omega/omega0)^2
    // 换回原始动态核时，静态项乘 -omega^2*s^2，辅助动态项再乘 r
    real_t r = ratio*ratio;
    bool liquid = model->isLiquid[model->isrc];
    cplx_t scale = grt_static_kernel_scale(mstat);
    for(int im = 0; im < GRT_SRC_M_NUM; ++im){
        cplx_t a = (1.0 - r)*scale;
        real_t b = r*r;
        // kernel 模块还输出液体中的非爆炸源系数，这些原始核不含公共的 omega^2 因子
        if(liquid && im != GRT_SRC_M_EX_INDEX){
            a = 1.0 - r;
            b = r;
        }
        for(int c = 0; c < 2; ++c){
            QWV[im][c] = w*(a*stat[im][c] + b*aux[im][c]) + (1.0 - w)*QWV[im][c];
            if(calc_uiz){
                QWV_uiz[im][c] = w*(a*stat_z[im][c] + b*aux_z[im][c]) + (1.0 - w)*QWV_uiz[im][c];
            }
        }
    }
}
