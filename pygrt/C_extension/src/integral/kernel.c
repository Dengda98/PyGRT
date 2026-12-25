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


/**
 * 合成接收点的 P-SV 位移核 q_m 和 w_m
 *
 * @param[in]     ircvup        接收层是否浅于震源层
 * @param[in]     R1            P-SV 波从震源到接收点的传播矩阵
 * @param[in]     R2            P-SV 波在震源背向接收点一侧的反射矩阵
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
        grt_cmat_vec_mul(2, R2, away[i], QWV[i]);
        QWV[i][0] += toward[i][0];
        QWV[i][1] += toward[i][1];
        grt_cmat_vec_mul(2, R1, QWV[i], QWV[i]);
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


/**
 * 双刚性边界下仅有四个非零分量，位移和深度导数共用相同的震源系数
 *
 * @param[out]  QWV  位移核或深度导数核
 * @param[in]   xi2  震源层的 (Vs/Vp)^2
 * @param[in]   fp   P 波的层厚比值或其深度导数
 * @param[in]   fs   S 波的层厚比值或其深度导数
 */
static void set_rigid_qwv(cplxChnlGrid QWV, real_t xi2, real_t fp, real_t fs)
{
    memset(QWV, 0, sizeof(cplxChnlGrid));
    QWV[GRT_SRC_M_EX_INDEX][1] =  2.0 * xi2 * fp;
    QWV[GRT_SRC_M_DD_INDEX][1] =  4.0 * xi2 * fp;
    QWV[GRT_SRC_M_DS_INDEX][0] = -2.0 * fs;
    QWV[GRT_SRC_M_DS_INDEX][2] =  2.0 * fs;
}


/**
 * 双刚性边界，k -> 0，位移基下按 (q, w, v) 取 R 的对角元
 *     V = (Vs, Vp, Vs),    g = mu * (1+delta, 1+delta, 1)
 *     R = -1 + 2*k*g*S + O(k^2)
 *
 *     刚性面    R = -1                                       => S = 0
 *     过界面    1+R2 = (g2/g1)*(1+R1) + O(k^2)               => S2 = S1
 *     过单层    dR = 2*k*h*(1+delta, 1-delta, 1) + O(k^2)    => dS = h/(rho*V^2)
 *
 * 深度 a 到 b 之间 S(a,b) = sum_i h_i/(rho_i*V_i^2)，H 为总厚度
 *     F = -S(0,zr)/S(0,H),    zr <= zs
 *       =  S(zr,H)/S(0,H),    zr >  zs
 *     dF/dzr = -1/(rho_r*V_r^2*S(0,H))
 *
 * @param[in]   mstat     静态模型状态
 * @param[out]  QWV       位移核
 * @param[in]   calc_uiz  是否计算深度导数
 * @param[out]  QWV_uiz   深度导数核
 */
static void static_rigid_kernel_k0(const MODEL1D_STATE *mstat, cplxChnlGrid QWV, bool calc_uiz, cplxChnlGrid QWV_uiz)
{
    const MODEL1D *mod = mstat->mod1d;
    bool fixed = grt_is_rigid_receiver(mod);
    if(fixed){
        memset(QWV, 0, sizeof(cplxChnlGrid));
        if(!calc_uiz){
            return;
        }
    }

    real_t sumP = 0.0, sumS = 0.0;
    real_t rcvP = 0.0, rcvS = 0.0;
    for(size_t i = 0; i + 1 < mod->n; ++i){
        real_t h = mod->Thk[i] / mod->Rho[i];
        real_t p = h * creal(mstat->layers[i].sa2);
        real_t s = h * creal(mstat->layers[i].sb2);
        sumP += p;
        sumS += s;
        if(mod->ircvup && i < mod->ircv){
            rcvP -= p;
            rcvS -= s;
        } else if(!mod->ircvup && i >= mod->ircv){
            rcvP += p;
            rcvS += s;
        }
    }

    real_t xi2 = creal(mstat->layers[mod->isrc].xi2);
    if(!fixed){
        set_rigid_qwv(QWV, xi2, rcvP/sumP, rcvS/sumS);
    }
    if(calc_uiz){
        size_t ir = mod->ircv;
        real_t fpz = -creal(mstat->layers[ir].sa2) / mod->Rho[ir] / sumP;
        real_t fsz = -creal(mstat->layers[ir].sb2) / mod->Rho[ir] / sumS;
        set_rigid_qwv(QWV_uiz, xi2, fpz, fsz);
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
