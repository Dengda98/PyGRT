/**
 * @file   kernel.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 * 
 *    动态或静态下计算核函数
 * 
 */

#include <stdbool.h>
#include "grt/common/RT_matrix.h"
#include "grt/common/matrix.h"
#include "grt/integral/kernel.h"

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
    if(mstat->stats == GRT_INVERSE_FAILURE){
        goto FAILURE;
    }
    grt_static_kernel_for_waves(mstat, k, stat, calc_uiz, stat_z, KERNEL_PSV_ONLY);
    if(mstat->stats == GRT_INVERSE_FAILURE){
        goto FAILURE;
    }

    // SH 始终使用目标频率下的动态解，只有过渡区还需要直接计算 P-SV
    bool transition = p < 2.0*p0;
    KERNEL_WAVES waves = transition ? KERNEL_ALL : KERNEL_SH_ONLY;
    grt_kernel_for_waves(mstat, k, QWV, calc_uiz, QWV_uiz, waves);
    if(mstat->stats == GRT_INVERSE_FAILURE){
        goto FAILURE;
    }

    // 在 1/|p| 上做五次平滑插值，端点处一、二阶导数均为零
    real_t w = 1.0;
    if(transition){
        real_t t = 2.0*(1.0 - ratio);
        w = t*t*t*(10.0 + t*(-15.0 + 6.0*t));
    }

    // 物理核 G = (1-r)*G_static + r*G(omega0)，r = (omega/omega0)^2
    // 换回原始动态核时，静态项乘 -omega^2*s^2，辅助动态项再乘 r
    real_t r = ratio*ratio;
    size_t isrc = model->isrc;
    bool liquid = model->isLiquid[isrc];
    cplx_t s2 = liquid ? mstat->sa2[isrc] : mstat->sb2[isrc];
    cplx_t scale = -omega*omega*s2;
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
    return;

    FAILURE:
    grt_update_mod1d_state_k(mstat, k);
    memset(QWV, 0, sizeof(cplxChnlGrid));
    if(calc_uiz){
        memset(QWV_uiz, 0, sizeof(cplxChnlGrid));
    }
}
