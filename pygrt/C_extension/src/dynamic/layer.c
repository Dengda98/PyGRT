/**
 * @file   layer.c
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

#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <string.h>

#include "grt/dynamic/layer.h"
#include "grt/common/model.h"
#include "grt/common/matrix.h"

#include "grt/common/checkerror.h"

/* 定义用于提取相邻两层物性参数的宏 */
#define MODEL_2LAYS_ATTRIB(MM, T, N) \
    T N##1 = MM->N[iy-1];\
    T N##2 = MM->N[iy];\


// 以 1 s/km 为分界，只在大慢度时约去反射透射系数中的公共幂次
static inline bool large_slowness(cplx_t p)
{
    return GRT_MAX(fabs(creal(p)), fabs(cimag(p))) > 1.0;
}

// 利用 eta^2 = p^2 - sa2 和 etb^2 = p^2 - sb2，避免大慢度时 p^2 - eta*etb 相消
static inline cplx_t p2_minus_eta_etb(const MODEL1D_STATE *mstat, size_t ia, size_t ib)
{
    cplx_t diff = mstat->eta[ia] - mstat->etb[ib];
    return 0.5 * (mstat->sa2[ia] + mstat->sb2[ib] + diff*diff);
}

static inline cplx_t vertical_slowness_difference(cplx_t e1, cplx_t e2, cplx_t s1sq, cplx_t s2sq)
{
    cplx_t sum = e1 + e2;
    return (sum == 0.0) ? e2 - e1 : (s1sq - s2sq)/sum;
}

static int __freeBound_R_PSV(const MODEL1D_STATE *mstat, size_t iy, real_t adsgn, cplx_t M[2][2])
{
    if(!mstat->mod1d->isLiquid[iy]){
        // 固体表面，公式(5.3.10-14)
        cplx_t p = mstat->p;
        cplx_t p2 = mstat->p2;
        cplx_t sb2 = mstat->sb2[iy];
        cplx_t eta = mstat->eta[iy];
        cplx_t etb = mstat->etb[iy];
        cplx_t gamma = p2 - 0.5*sb2;
        cplx_t Delta, numer;
        if(large_slowness(p)){
            // 分子分母同除以 p^2
            cplx_t cb2 = GRT_SQUARE(mstat->c_phase)*sb2;
            Delta = sb2 - p2_minus_eta_etb(mstat, iy, iy) - 0.25*sb2*cb2;
            numer = p2 + eta*etb - sb2 + 0.25*sb2*cb2;
            gamma = 1.0 - 0.5*cb2;
        } else {
            cplx_t sb4_4 = 0.25*sb2*sb2;
            Delta = p2*(-p2 + eta*etb + sb2) - sb4_4;
            numer = p2*(p2 + eta*etb - sb2) + sb4_4;
        }
        if(Delta == 0.0){
            return GRT_INVERSE_FAILURE;
        }
        Delta = 1.0 / Delta;
        M[0][0] = numer * Delta;
        M[0][1] = 2.0 * etb * gamma * Delta * p * adsgn;
        M[1][0] = 2.0 * eta * gamma * Delta * p * adsgn;
        M[1][1] = M[0][0];
    }
    else {
        // 液体表面
        M[0][0] = -1.0;
        M[1][1] = M[0][1] = M[1][0] = 0.0;
    }
    return GRT_INVERSE_SUCCESS;
}

static int __freeBound_R_SH(bool isLiquid, cplx_t *ML)
{
    if( ! isLiquid){
        // 固体表面
        *ML = 1.0;
    }
    else {
        // 液体表面
        *ML = 0.0;
    }
    return GRT_INVERSE_SUCCESS;
}

static int __rigidBound_R_PSV(const MODEL1D_STATE *mstat, size_t iy, real_t adsgn, cplx_t M[2][2])
{
    if(!mstat->mod1d->isLiquid[iy]){
        // 固体表面
        cplx_t p = mstat->p;
        cplx_t eta = mstat->eta[iy];
        cplx_t etb = mstat->etb[iy];
        cplx_t Delta = large_slowness(p) ? -p2_minus_eta_etb(mstat, iy, iy) : eta*etb - mstat->p2;
        if(Delta == 0.0){
            return GRT_INVERSE_FAILURE;
        }
        Delta = 1.0 / Delta;
        M[0][0] = (eta*etb + mstat->p2) * Delta;
        M[0][1] = 2.0 * etb * Delta * p * adsgn;
        M[1][0] = 2.0 * eta * Delta * p * adsgn;
        M[1][1] = M[0][0];
    }
    else {
        // 液体表面
        M[0][0] = 1.0;
        M[1][1] = M[0][1] = M[1][0] = 0.0;
    }
    return GRT_INVERSE_SUCCESS;
}

static int __rigidBound_R_SH(bool isLiquid, cplx_t *ML)
{
    if( ! isLiquid){
        // 固体表面
        *ML = - 1.0;
    }
    else {
        // 液体表面
        *ML = 0.0;
    }
    return GRT_INVERSE_SUCCESS;
}

void grt_topbound_RU_PSV(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    if(mod1d->topbound == GRT_BOUND_FREE){
        mstat->M_top.stats = __freeBound_R_PSV(mstat, 0, 1.0, mstat->M_top.RU);
    }
    else if(mod1d->topbound == GRT_BOUND_RIGID){
        mstat->M_top.stats = __rigidBound_R_PSV(mstat, 0, 1.0, mstat->M_top.RU);
    }
    else if(mod1d->topbound == GRT_BOUND_HALFSPACE){
        memset(mstat->M_top.RU, 0, sizeof(cplx_t)*4);
        mstat->M_top.stats = GRT_INVERSE_SUCCESS;
    }
    else{
        GRTRaiseError("Wrong execution.");
    }
    // RU 不需要时延
}

void grt_topbound_RU_SH(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    bool isLiquid = mod1d->isLiquid[0];
    if(mod1d->topbound == GRT_BOUND_FREE){
        mstat->M_top.stats = __freeBound_R_SH(isLiquid, &mstat->M_top.RUL);
    }
    else if(mod1d->topbound == GRT_BOUND_RIGID){
        mstat->M_top.stats = __rigidBound_R_SH(isLiquid, &mstat->M_top.RUL);
    }
    else if(mod1d->topbound == GRT_BOUND_HALFSPACE){
        mstat->M_top.RUL = 0.0;
        mstat->M_top.stats = GRT_INVERSE_SUCCESS;
    }
    else{
        GRTRaiseError("Wrong execution.");
    }
    // RU 不需要时延
}

void grt_botbound_RD_PSV(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    size_t nlay = mod1d->n;
    cplx_t eta = mstat->eta[nlay-2];
    cplx_t etb = mstat->etb[nlay-2];
    if(mod1d->botbound == GRT_BOUND_FREE){
        mstat->M_bot.stats = __freeBound_R_PSV(mstat, nlay-2, -1.0, mstat->M_bot.RD);
    }
    else if(mod1d->botbound == GRT_BOUND_RIGID){
        mstat->M_bot.stats = __rigidBound_R_PSV(mstat, nlay-2, -1.0, mstat->M_bot.RD);
    }
    else if(mod1d->botbound == GRT_BOUND_HALFSPACE){
        grt_RT_matrix_PSV(mstat, nlay-1, &mstat->M_bot);
    }
    else{
        GRTRaiseError("Wrong execution.");
    }

    // 时延 RD
    cplx_t omega = mstat->omega;
    real_t thk = mod1d->Thk[nlay-2];

    cplx_t exa, exb, ex2a, ex2b, exab;
    exa = exp(- omega*thk*eta);
    exb = exp(- omega*thk*etb);
    ex2a = exa * exa;
    ex2b = exb * exb;
    exab = exa * exb;

    mstat->M_bot.RD[0][0] *= ex2a;   mstat->M_bot.RD[0][1] *= exab;
    mstat->M_bot.RD[1][0] *= exab;   mstat->M_bot.RD[1][1] *= ex2b;
}

void grt_botbound_RD_SH(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    size_t nlay = mod1d->n;
    cplx_t etb = mstat->etb[nlay-2];
    bool isLiquid = mod1d->isLiquid[nlay-2];
    if(mod1d->botbound == GRT_BOUND_FREE){
        mstat->M_bot.stats = __freeBound_R_SH(isLiquid, &mstat->M_bot.RDL);
    }
    else if(mod1d->botbound == GRT_BOUND_RIGID){
        mstat->M_bot.stats = __rigidBound_R_SH(isLiquid, &mstat->M_bot.RDL);
    }
    else if(mod1d->botbound == GRT_BOUND_HALFSPACE){
        grt_RT_matrix_SH(mstat, nlay-1, &mstat->M_bot);
    }
    else{
        GRTRaiseError("Wrong execution.");
    }

    // 时延 RD
    cplx_t omega = mstat->omega;
    real_t thk = mod1d->Thk[nlay-2];

    cplx_t exb, ex2b;
    exb = exp(- omega*thk*etb);
    ex2b = exb * exb;

    mstat->M_bot.RDL *= ex2b;
}


void grt_wave2qwv_REV_PSV(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    size_t ircv = mod1d->ircv;
    cplx_t D11[2][2], D12[2][2];
    grt_get_layer_D11(mstat, ircv, D11);
    grt_get_layer_D12(mstat, ircv, D12);

    // 公式(5.7.7,25)
    if(mod1d->ircvup){// 震源更深
        grt_cmat2x2_mul(D12, mstat->M_FA.RU, mstat->R_EV);
        grt_cmat2x2_add(D11, mstat->R_EV, mstat->R_EV);
    } else { // 接收点更深
        grt_cmat2x2_mul(D11, mstat->M_BL.RD, mstat->R_EV);
        grt_cmat2x2_add(D12, mstat->R_EV, mstat->R_EV);
    }
}


void grt_wave2qwv_REV_SH(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    size_t ircv = mod1d->ircv;
    bool   isLiquid = mod1d->isLiquid[ircv];

    if( ! isLiquid){
        // 位于固体层
        // 公式(5.2.19)
        if(mod1d->ircvup){// 震源更深
            mstat->R_EVL = (1.0 + mstat->M_FA.RUL);
        } else {
            mstat->R_EVL = (1.0 + mstat->M_BL.RDL);
        }
    } else {
        // 位于液体层
        mstat->R_EVL = 0.0;
    }
}


void grt_wave2qwv_z_REV_PSV(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    size_t ircv = mod1d->ircv;
    cplx_t D11[2][2], D12[2][2];
    grt_get_layer_D11_uiz(mstat, ircv, D11);
    grt_get_layer_D12_uiz(mstat, ircv, D12);

    // 公式(5.7.7,25)
    if(mod1d->ircvup){// 震源更深
        grt_cmat2x2_mul(D12, mstat->M_FA.RU, mstat->uiz_R_EV);
        grt_cmat2x2_add(D11, mstat->uiz_R_EV, mstat->uiz_R_EV);
    } else { // 接收点更深
        grt_cmat2x2_mul(D11, mstat->M_BL.RD, mstat->uiz_R_EV);
        grt_cmat2x2_add(D12, mstat->uiz_R_EV, mstat->uiz_R_EV);
    }
}    


void grt_wave2qwv_z_REV_SH(MODEL1D_STATE *mstat)
{
    MODEL1D *mod1d = mstat->mod1d;
    size_t ircv = mod1d->ircv;
    cplx_t etb = mstat->etb[ircv];
    bool   isLiquid = mod1d->isLiquid[ircv];
    
    // 将垂直波函数转为ui,z在(B_m, P_m, C_m)系下的分量
    // 新推导的公式
    cplx_t b = mstat->omega * etb;

    if( ! isLiquid){
        // 位于固体层
        if(mod1d->ircvup){// 震源更深
            mstat->uiz_R_EVL = (1.0 - mstat->M_FA.RUL)*b;
        } else { // 接收点更深
            mstat->uiz_R_EVL = (mstat->M_BL.RDL - 1.0)*b;
        }
    } else {
        // 位于液体层
        mstat->uiz_R_EVL = 0.0;
    }
}    


void grt_RT_matrix_ll_PSV(const MODEL1D_STATE *mstat, size_t iy, RT_MATRIX *M)
{
    MODEL_2LAYS_ATTRIB(mstat, cplx_t, eta);
    MODEL_2LAYS_ATTRIB(mstat->mod1d, real_t, Rho);

    cplx_t A = eta1*Rho2 + eta2*Rho1;
    if(A==0.0){
        M->stats = GRT_INVERSE_FAILURE;
        return;
    }

    M->RD[0][0] = (eta1*Rho2 - eta2*Rho1)/A;
    M->RD[0][1] = M->RD[1][0] = M->RD[1][1] = 0.0;
    
    M->RU[0][0] = (eta2*Rho1 - eta1*Rho2)/A;
    M->RU[0][1] = M->RU[1][0] = M->RU[1][1] = 0.0;

    M->TD[0][0] = 2.0*eta1*Rho1/A;
    M->TD[0][1] = M->TD[1][0] = M->TD[1][1] = 0.0;

    M->TU[0][0] = 2.0*eta2*Rho2/A;
    M->TU[0][1] = M->TU[1][0] = M->TU[1][1] = 0.0;

}

void grt_RT_matrix_ll_SH(RT_MATRIX *M)
{
    M->RDL = 0.0;
    M->RUL = 0.0;
    M->TDL = 0.0;
    M->TUL = 0.0;
}



void grt_RT_matrix_ls_PSV(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    // 按液体和固体排列物性参数，界面方向决定反射透射矩阵的位置和转换波符号
    size_t fluid = iy - 1;
    size_t solid = iy;
    int sgn = 1;
    cplx_t (*pRD)[2], (*pRU)[2], (*pTD)[2], (*pTU)[2];
    if(mstat->mod1d->isLiquid[fluid]){
        pRD = M->RD;    pRU = M->RU;
        pTD = M->TD;    pTU = M->TU;
    } else {
        GRT_SWAP(size_t, fluid, solid);
        sgn = -1;
        pRD = M->RU;    pRU = M->RD;
        pTD = M->TU;    pTU = M->TD;
    }
    if(mstat->mod1d->isLiquid[solid]){
        GRTRaiseError("fluid-fluid interface is not allowed.");
    }

    real_t Rho1 = mstat->mod1d->Rho[fluid];
    cplx_t eta1 = mstat->eta[fluid];
    cplx_t eta2 = mstat->eta[solid];
    cplx_t etb2 = mstat->etb[solid];
    cplx_t sb2_2 = mstat->sb2[solid];
    cplx_t mu2 = mstat->mu[solid];

    cplx_t gamma = mstat->p2 - 0.5*sb2_2;
    cplx_t gammaT = gamma;
    cplx_t ps = sgn * mstat->p;
    cplx_t diff, sum, b;
    if(large_slowness(mstat->p)){
        // 分子分母同除以 p^3，先展开 gamma^2 - p^2*eta2*etb2 消去 p^4 项
        cplx_t c = mstat->c_phase;
        cplx_t cb2 = c*c*sb2_2;
        eta1 *= c;
        eta2 *= c;
        etb2 *= c;
        ps = sgn;
        gammaT = 1.0 - 0.5*cb2;
        diff = 4.0*mu2*eta1*(p2_minus_eta_etb(mstat, solid, solid) - sb2_2 + 0.25*sb2_2*cb2);
        sum = 4.0*mu2*eta1*(gamma*gammaT + mstat->p2*eta2*etb2);
        b = Rho1*cb2*eta2;
    } else {
        cplx_t a = 4.0*gamma*gamma*eta1*mu2;
        cplx_t d = 4.0*mstat->p2*mu2*eta1*eta2*etb2;
        diff = a - d;
        sum = a + d;
        b = Rho1*sb2_2*eta2;
    }
    cplx_t denom = diff + b;
    if(denom == 0.0){
        M->stats = GRT_INVERSE_FAILURE;
        return;
    }

    // 液体在上时的系数，固液互换时只改变转换波符号
    cplx_t inv = 1.0 / denom;
    pRD[0][0] = (diff - b)*inv;
    pRD[0][1] = pRD[1][0] = pRD[1][1] = 0.0;

    pRU[0][0] = -(sum - b)*inv;
    pRU[0][1] = -8.0*gamma*eta1*etb2*mu2*ps*inv;
    pRU[1][0] = -8.0*gamma*eta1*eta2*mu2*ps*inv;
    pRU[1][1] = -(sum + b)*inv;

    pTD[0][0] = -4.0*gammaT*eta1*Rho1*inv;
    pTD[1][0] = -4.0*eta1*Rho1*eta2*ps*inv;
    pTD[0][1] = pTD[1][1] = 0.0;

    pTU[0][0] = -4.0*gammaT*eta2*mu2*sb2_2*inv;
    pTU[0][1] = -4.0*eta2*mu2*sb2_2*etb2*ps*inv;
    pTU[1][0] = pTU[1][1] = 0.0;
}

void grt_RT_mat3x3_ls_PSV(const MODEL1D_STATE *mstat, const size_t iy, cplx_t RT[3][3])
{
    RT_MATRIX M = {0};
    grt_RT_matrix_ls_PSV(mstat, iy, &M);
    if(M.stats == GRT_INVERSE_FAILURE){
        GRTRaiseError("Singular liquid-solid interface.");
    }

    // 将液体 P、固体 P 和 SV 按固定顺序排列
    const cplx_t (*R)[2], (*Tin)[2], (*Tout)[2];
    if(mstat->mod1d->isLiquid[iy-1]){
        RT[0][0] = M.RD[0][0];
        R = M.RU;
        Tin = M.TD;
        Tout = M.TU;
    } else {
        RT[0][0] = M.RU[0][0];
        R = M.RD;
        Tin = M.TU;
        Tout = M.TD;
    }
    for(int i = 0; i < 2; ++i){
        RT[i+1][0] = Tin[i][0];
        RT[0][i+1] = Tout[0][i];
        for(int j = 0; j < 2; ++j){
            RT[i+1][j+1] = R[i][j];
        }
    }
}

void grt_Q_mat3x3_ls_PSV(const MODEL1D_STATE *mstat, const size_t iy, cplx_t Qin[3][3], cplx_t Qout[3][3])
{
    size_t fluid = iy - 1;
    size_t solid = iy;
    int sgn = 1;
    if(!mstat->mod1d->isLiquid[fluid]){
        GRT_SWAP(size_t, fluid, solid);
        sgn = -1;
    }
    if(mstat->mod1d->isLiquid[solid]){
        GRTRaiseError("fluid-fluid interface is not allowed.");
    }

    real_t Rho1 = mstat->mod1d->Rho[fluid];
    cplx_t eta1 = mstat->eta[fluid];
    cplx_t eta2 = mstat->eta[solid];
    cplx_t etb2 = mstat->etb[solid];
    cplx_t mu2 = mstat->mu[solid];
    cplx_t p = mstat->p;
    cplx_t gam = mstat->p2 - 0.5*mstat->sb2[solid];

    Qin[0][0] = - sgn * eta1;
    Qin[0][1] = - sgn * eta2;
    Qin[0][2] = -p;

    Qin[1][0] = - Rho1/mu2;
    Qin[1][1] = - 2.0*gam;
    Qin[1][2] = - sgn * 2.0*p*etb2;

    Qin[2][0] = 0.0;
    Qin[2][1] = - sgn * 2.0*p*eta2;
    Qin[2][2] = - 2.0*gam;


    Qout[0][0] = - sgn * eta1;
    Qout[0][1] = - sgn * eta2;
    Qout[0][2] = p;

    Qout[1][0] = Rho1/mu2;
    Qout[1][1] = 2.0*gam;
    Qout[1][2] = - sgn * 2.0*p*etb2;

    Qout[2][0] = 0.0;
    Qout[2][1] = - sgn * 2.0*p*eta2;
    Qout[2][2] = 2.0*gam;
}

void grt_RT_matrix_ls_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL_2LAYS_ATTRIB(mstat->mod1d, bool, isLiquid);
    
    // 后缀1表示上层的液体的物理参数，后缀2表示下层的固体的物理参数
    // 若mu2==0, 则下层为液体，参数需相互交换 

    // 讨论液-固 or 固-液
    if(isLiquid1 && isLiquid2){
        GRTRaiseError("fluid-fluid interface is not allowed.\n");
    }

    // 使用指针
    cplx_t *pRDL, *pRUL;
    cplx_t *pTDL, *pTUL;
    if(isLiquid1){
        pRDL = &M->RDL; pRUL = &M->RUL;
        pTDL = &M->TDL; pTUL = &M->TUL;
    } else {
        pRDL = &M->RUL; pRUL = &M->RDL;
        pTDL = &M->TUL; pTUL = &M->TDL;
    }

    *pRDL = 0.0;
    *pRUL = 1.0;
    *pTDL = 0.0;
    *pTUL = 0.0;
}



void grt_RT_matrix_ss_PSV(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL_2LAYS_ATTRIB(mstat, cplx_t, eta);
    MODEL_2LAYS_ATTRIB(mstat, cplx_t, etb);
    MODEL_2LAYS_ATTRIB(mstat, cplx_t, mu);
    cplx_t sb2_1 = mstat->sb2[iy-1];
    cplx_t sb2_2 = mstat->sb2[iy];
    MODEL_2LAYS_ATTRIB(mstat->mod1d, real_t, Rho);

    // 密度和剪切模量相同时，P 和 SV 解耦，约去公共的 etb 以避免共同 S 波临界点的 0/0
    if((Rho1 == Rho2) && (mu1 == mu2)){
        memset(M->RD, 0, sizeof(M->RD));
        memset(M->RU, 0, sizeof(M->RU));
        memset(M->TD, 0, sizeof(M->TD));
        memset(M->TU, 0, sizeof(M->TU));
        M->TD[1][1] = M->TU[1][1] = 1.0;

        // 完全相同的介质在共同 P 波临界点也全透射
        cplx_t sa2_1 = mstat->sa2[iy-1];
        cplx_t sa2_2 = mstat->sa2[iy];
        if(sa2_1 == sa2_2){
            M->TD[0][0] = M->TU[0][0] = 1.0;
            return;
        }

        cplx_t sum = eta1 + eta2;
        if(sum == 0.0){
            M->stats = GRT_INVERSE_FAILURE;
            return;
        }
        // 用平方差计算 (eta1 - eta2)/(eta1 + eta2)，避免大慢度下相消
        cplx_t inv = 1.0 / sum;
        M->RD[0][0] = (sa2_2 - sa2_1)*inv*inv;
        M->RU[0][0] = -M->RD[0][0];
        M->TD[0][0] = 2.0*eta1*inv;
        M->TU[0][0] = 2.0*eta2*inv;
        return;
    }

    // 定义一些中间变量来简化运算和书写
    cplx_t p = mstat->p;
    cplx_t p2 = mstat->p2;
    // 先相减再相除，保证相同复剪切模量时 q 严格为零
    cplx_t invmu2 = 1.0/mu2;
    cplx_t q = (mu1 - mu2)*invmu2;
    cplx_t g = sb2_2;
    cplx_t h = Rho1*invmu2;

    real_t rho12 = Rho1 / Rho2;
    real_t rho21 = Rho2 / Rho1;

    cplx_t gammaP0 = eta1*etb2 + eta2*etb1;
    cplx_t gammaP1 = p2 + eta1*etb1;
    cplx_t gammaP2 = p2 + eta2*etb2;
    cplx_t gammaS1, gammaS2, gammaS12, gammaS21;
    cplx_t deta, detb, pq, hs;
    if(large_slowness(p)){
        // 分子分母同除以 p^2，将 p^2*q 和 h 分别替换为 q 和 h/p^2
        pq = q;
        hs = h * GRT_SQUARE(mstat->c_phase);
        gammaS1  = p2_minus_eta_etb(mstat, iy-1, iy-1);
        gammaS2  = p2_minus_eta_etb(mstat, iy,   iy);
        gammaS12 = p2_minus_eta_etb(mstat, iy-1, iy);
        gammaS21 = p2_minus_eta_etb(mstat, iy,   iy-1);
        // 利用平方差计算相邻层垂向慢度之差，共同临界点的差为零
        deta = vertical_slowness_difference(eta1, eta2, mstat->sa2[iy-1], mstat->sa2[iy]);
        detb = vertical_slowness_difference(etb1, etb2, sb2_1, sb2_2);
    } else {
        pq = p2*q;
        hs = h;
        gammaS1  = p2 - eta1*etb1;
        gammaS2  = p2 - eta2*etb2;
        gammaS12 = p2 - eta1*etb2;
        gammaS21 = p2 - eta2*etb1;
        deta = eta2 - eta1;
        detb = etb2 - etb1;
    }

    cplx_t gammaS0 = gammaS21 - gammaS12;
    cplx_t pq2 = pq*q;
    cplx_t pqh = pq*h;
    cplx_t gh4 = 0.25*g*hs;
    cplx_t Delta = pq2*gammaS1*gammaS2 + pqh*(rho21*gammaS1 - gammaS2)
                 + gh4*(rho12*gammaS2 + rho21*gammaS1 - 2.0*p2 - gammaP0);

    if( Delta == 0.0 ){
        M->stats = GRT_INVERSE_FAILURE;
        return;
    } 

    Delta = 1.0 / Delta;

    cplx_t tmp;

    // REFELCTION
    //------------------ RD -----------------------------------
    // rpp+
    M->RD[0][0] = ( - pq2*gammaP1*gammaS2 - pqh*(rho21*gammaP1 - gammaS2)
                    - gh4*(rho12*gammaS2 + rho21*gammaP1 - 2.0*p2 + gammaS0)) * Delta;
    // rsp+
    tmp = ( - pq2*gammaS2 + 0.5*q*hs*(gammaS2 - 2.0*p2*rho21)
                    + gh4*(1.0-rho21)) * Delta * (-2.0);
    M->RD[0][1] = etb1*p*tmp;
    // rps+
    M->RD[1][0] = eta1*p*tmp;
    // rss+
    M->RD[1][1] = ( - pq2*gammaP1*gammaS2 - pqh*(rho21*gammaP1 - gammaS2)
                    - gh4*(rho12*gammaS2 + rho21*gammaP1 - 2.0*p2 - gammaS0)) * Delta;
    //------------------ RU -----------------------------------
    // rpp-
    M->RU[0][0] = ( - pq2*gammaS1*gammaP2 - pqh*(rho21*gammaS1 - gammaP2)
                    - gh4*(rho12*gammaP2 + rho21*gammaS1 - 2.0*p2 - gammaS0)) * Delta;
    // rsp-
    tmp = ( - pq2*gammaS1 - 0.5*q*hs*(rho21*gammaS1 - 2.0*p2)
                    + gh4*(1.0-rho12)) * Delta * (2.0);
    M->RU[0][1] = etb2*p*tmp;
    // rps-
    M->RU[1][0] = eta2*p*tmp;
    // rss-
    M->RU[1][1] = ( - pq2*gammaS1*gammaP2 - pqh*(rho21*gammaS1 - gammaP2)
                    - gh4*(rho12*gammaP2 + rho21*gammaS1 - 2.0*p2 + gammaS0)) * Delta;

    // REFRACTION
    tmp = h*(pq*detb - 0.5*hs*(rho21*etb1+etb2)) * Delta;
    M->TD[0][0] = eta1*tmp;      M->TU[0][0] = (rho21*eta2) * tmp;
    tmp = hs*(q*gammaS12 - 0.5*h*(1.0-rho21)) * Delta;
    M->TD[0][1] = etb1*p*tmp;    M->TU[1][0] = (rho21*eta2) * p * tmp;
    tmp = hs*(q*gammaS21 - 0.5*h*(1.0-rho21)) * Delta;
    M->TD[1][0] = eta1*p*tmp;    M->TU[0][1] = (rho21*etb2) * p * tmp;
    tmp = h*(pq*deta - 0.5*hs*(rho21*eta1+eta2)) * Delta;
    M->TD[1][1] = etb1*tmp;      M->TU[1][1] = (rho21*etb2) * tmp;
}


void grt_RT_matrix_ss_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL_2LAYS_ATTRIB(mstat, cplx_t, etb);
    MODEL_2LAYS_ATTRIB(mstat, cplx_t, mu);

    // 两侧垂向慢度相同时约去公共因子，包括共同临界慢度下的 0/0
    cplx_t z1 = mu1;
    cplx_t z2 = mu2;
    if(etb1 != etb2){
        z1 *= etb1;
        z2 *= etb2;
    }

    cplx_t denom = z1 + z2;
    if(denom == 0.0){
        M->stats = GRT_INVERSE_FAILURE;
        return;
    }
    cplx_t inv = 1.0 / denom;
    M->RUL = (z2 - z1) * inv;
    M->RDL = -M->RUL;
    M->TDL = 2.0*z1 * inv;
    M->TUL = 2.0*z2 * inv;
}



void grt_RT_matrix_PSV(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL_2LAYS_ATTRIB(mstat->mod1d, bool, isLiquid);
    
    // 根据界面两侧的具体情况选择函数
    if(!isLiquid1 && !isLiquid2){
        grt_RT_matrix_ss_PSV(mstat, iy, M);
    }
    else if(isLiquid1 && isLiquid2){
        grt_RT_matrix_ll_PSV(mstat, iy, M);
    }
    else{
        grt_RT_matrix_ls_PSV(mstat, iy, M);
    }
}


void grt_RT_matrix_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL_2LAYS_ATTRIB(mstat->mod1d, bool, isLiquid);
    
    // 根据界面两侧的具体情况选择函数
    if(!isLiquid1 && !isLiquid2){
        grt_RT_matrix_ss_SH(mstat, iy, M);
    }
    else if(isLiquid1 && isLiquid2){
        grt_RT_matrix_ll_SH(M);
    }
    else{
        grt_RT_matrix_ls_SH(mstat, iy, M);
    }
}


void grt_delay_RT_matrix(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL1D *mod1d = mstat->mod1d;
    real_t thk = mod1d->Thk[iy-1];
    cplx_t eta1 = mstat->eta[iy-1];
    cplx_t etb1 = mstat->etb[iy-1];
    cplx_t omega = mstat->omega;

    cplx_t exa, exb, ex2a, ex2b, exab;
    exa = exp(- omega*thk*eta1);
    exb = exp(- omega*thk*etb1);
    ex2a = exa * exa;
    ex2b = exb * exb;
    exab = exa * exb;

    M->RD[0][0] *= ex2a;   M->RD[0][1] *= exab;
    M->RD[1][0] *= exab;   M->RD[1][1] *= ex2b;

    M->TD[0][0] *= exa;    M->TD[0][1] *= exb;
    M->TD[1][0] *= exa;    M->TD[1][1] *= exb;

    M->TU[0][0] *= exa;    M->TU[0][1] *= exa;
    M->TU[1][0] *= exb;    M->TU[1][1] *= exb;

    M->RDL *= ex2b;
    M->TDL *= exb;
    M->TUL *= exb;
}

void grt_delay_RT_matrix_PSV(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL1D *mod1d = mstat->mod1d;
    real_t thk = mod1d->Thk[iy-1];
    cplx_t eta1 = mstat->eta[iy-1];
    cplx_t etb1 = mstat->etb[iy-1];
    cplx_t omega = mstat->omega;

    cplx_t exa, exb, ex2a, ex2b, exab;
    exa = exp(- omega*thk*eta1);
    exb = exp(- omega*thk*etb1);
    ex2a = exa * exa;
    ex2b = exb * exb;
    exab = exa * exb;

    M->RD[0][0] *= ex2a;   M->RD[0][1] *= exab;
    M->RD[1][0] *= exab;   M->RD[1][1] *= ex2b;

    M->TD[0][0] *= exa;    M->TD[0][1] *= exb;
    M->TD[1][0] *= exa;    M->TD[1][1] *= exb;

    M->TU[0][0] *= exa;    M->TU[0][1] *= exa;
    M->TU[1][0] *= exb;    M->TU[1][1] *= exb;
}

void grt_delay_RT_matrix_SH(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL1D *mod1d = mstat->mod1d;
    real_t thk = mod1d->Thk[iy-1];
    cplx_t etb1 = mstat->etb[iy-1];
    cplx_t omega = mstat->omega;

    cplx_t exb, ex2b;
    exb = exp(- omega*thk*etb1);
    ex2b = exb * exb;

    M->RDL *= ex2b;
    M->TDL *= exb;
    M->TUL *= exb;
}



void grt_delay_GRT_matrix(const MODEL1D_STATE *mstat, const size_t iy, RT_MATRIX *M)
{
    MODEL1D *mod1d = mstat->mod1d;
    real_t thk = mod1d->Thk[iy-1];
    cplx_t eta1 = mstat->eta[iy-1];
    cplx_t etb1 = mstat->etb[iy-1];
    cplx_t omega = mstat->omega;
    
    cplx_t exa, exb, ex2a, ex2b, exab;
    exa = exp(- omega*thk*eta1);
    exb = exp(- omega*thk*etb1);
    ex2a = exa * exa;
    ex2b = exb * exb;
    exab = exa * exb;

    M->RU[0][0] *= ex2a;    M->RU[0][1] *= exab;  
    M->RU[1][0] *= exab;    M->RU[1][1] *= ex2b;  
    
    M->TD[0][0] *= exa;     M->TD[0][1] *= exa; 
    M->TD[1][0] *= exb;     M->TD[1][1] *= exb;

    M->TU[0][0] *= exa;     M->TU[0][1] *= exb; 
    M->TU[1][0] *= exa;     M->TU[1][1] *= exb;

    M->RUL *= ex2b;
    M->TDL *= exb;
    M->TUL *= exb;
}


void grt_get_layer_D(const MODEL1D_STATE *mstat, const size_t iy, bool inverse, cplx_t D[4][4])
{
    // 第iy层物理量
    cplx_t k = mstat->k;
    cplx_t kk = k*k;
    cplx_t a = mstat->omega * mstat->eta[iy];
    cplx_t b = mstat->omega * mstat->etb[iy];
    cplx_t mu = mstat->mu[iy];
    cplx_t kb2 = GRT_SQUARE(mstat->omega) * mstat->sb2[iy];
    real_t rho = mstat->mod1d->Rho[iy];
    cplx_t Omg;
    if(! mstat->mod1d->isLiquid[iy]){
        Omg = kk - 0.5*kb2;
        if( ! inverse ){
            D[0][0] = k;           D[0][1] = b;           D[0][2] = k;            D[0][3] = -b;
            D[1][0] = a;           D[1][1] = k;           D[1][2] = -a;           D[1][3] = k;
            D[2][0] = 2*mu*Omg;    D[2][1] = 2*k*mu*b;    D[2][2] = 2*mu*Omg;     D[2][3] = -2*k*mu*b;
            D[3][0] = 2*k*mu*a;    D[3][1] = 2*mu*Omg;    D[3][2] = -2*k*mu*a;    D[3][3] = 2*mu*Omg;
        } else {
            D[0][0] = -2*k*mu*a*b;    D[0][1] =  2*mu*Omg*b;    D[0][2] =  a*b;    D[0][3] = -k*b;
            D[1][0] =  2*mu*Omg*a;    D[1][1] = -2*k*mu*a*b;    D[1][2] = -k*a;    D[1][3] =  a*b;
            D[2][0] = -2*k*mu*a*b;    D[2][1] = -2*mu*Omg*b;    D[2][2] =  a*b;    D[2][3] =  k*b;
            D[3][0] = -2*mu*Omg*a;    D[3][1] = -2*k*mu*a*b;    D[3][2] =  k*a;    D[3][3] =  a*b;
            for(int i=0; i<4; ++i){
                for(int j=0; j<4; ++j){
                    D[i][j] /= - 2*mu*kb2*a*b;
                }
            }
        }
    } else {
        Omg = rho * GRT_SQUARE(mstat->omega);
        memset(D, 0, sizeof(cplx_t)*16);
        if(!inverse){
            D[0][0] = k;       D[0][2] = k;
            D[1][0] = a;       D[1][2] = -a;
            D[2][0] = -Omg;    D[2][2] = -Omg;
        } else {
            // 液体层只用法向位移和法向应力恢复上下行 P 波
            D[0][1] =  0.5/a;    D[0][2] = -0.5/Omg;
            D[2][1] = -0.5/a;    D[2][2] = -0.5/Omg;
        }
    }
}

void grt_get_layer_D11(const MODEL1D_STATE *mstat, const size_t iy, cplx_t D[2][2])
{
    cplx_t k = mstat->k;
    cplx_t a = mstat->omega * mstat->eta[iy];
    cplx_t b = mstat->omega * mstat->etb[iy];
    if(! mstat->mod1d->isLiquid[iy]){
        D[0][0] = k;    D[0][1] = b;
        D[1][0] = a;    D[1][1] = k;
    } else {
        D[0][0] = k;    D[0][1] = 0.0;
        D[1][0] = a;    D[1][1] = 0.0;
    }
    
}

void grt_get_layer_D12(const MODEL1D_STATE *mstat, const size_t iy, cplx_t D[2][2])
{
    cplx_t k = mstat->k;
    cplx_t a = mstat->omega * mstat->eta[iy];
    cplx_t b = mstat->omega * mstat->etb[iy];
    if(! mstat->mod1d->isLiquid[iy]){
        D[0][0] = k;     D[0][1] = -b;
        D[1][0] = -a;    D[1][1] = k;
    } else {
        D[0][0] = k;     D[0][1] = 0.0;
        D[1][0] = -a;    D[1][1] = 0.0;
    }
}

void grt_get_layer_D11_uiz(const MODEL1D_STATE *mstat, const size_t iy, cplx_t D[2][2])
{
    cplx_t k = mstat->k;
    cplx_t a = mstat->omega * mstat->eta[iy];
    cplx_t b = mstat->omega * mstat->etb[iy];

    if(! mstat->mod1d->isLiquid[iy]){
        D[0][0] = a*k;    D[0][1] = b*b;
        D[1][0] = a*a;    D[1][1] = b*k;
    } else {
        D[0][0] = a*k;    D[0][1] = 0.0;
        D[1][0] = a*a;    D[1][1] = 0.0;
    }
}

void grt_get_layer_D12_uiz(const MODEL1D_STATE *mstat, const size_t iy, cplx_t D[2][2])
{
    cplx_t k = mstat->k;
    cplx_t a = mstat->omega * mstat->eta[iy];
    cplx_t b = mstat->omega * mstat->etb[iy];

    if(! mstat->mod1d->isLiquid[iy]){
        D[0][0] = - a*k;    D[0][1] = b*b;
        D[1][0] = a*a;      D[1][1] = - b*k;
    } else {
        D[0][0] = - a*k;    D[0][1] = 0.0;
        D[1][0] = a*a;      D[1][1] = 0.0;
    }
}

void grt_get_layer_D21(const MODEL1D_STATE *mstat, const size_t iy, cplx_t D[2][2])
{
    cplx_t k = mstat->k;
    cplx_t a = mstat->omega * mstat->eta[iy];
    cplx_t b = mstat->omega * mstat->etb[iy];
    cplx_t mu = mstat->mu[iy];
    cplx_t kb2 = GRT_SQUARE(mstat->omega) * mstat->sb2[iy];
    real_t rho = mstat->mod1d->Rho[iy];
    cplx_t Omg;
    if(! mstat->mod1d->isLiquid[iy]){
        Omg = k*k - 0.5*kb2;
        D[0][0] = 2*mu*Omg;    D[0][1] = 2*k*mu*b;
        D[1][0] = 2*k*mu*a;    D[1][1] = 2*mu*Omg;
    } else {
        D[0][0] = - rho * GRT_SQUARE(mstat->omega);    D[0][1] = 0.0;
        D[1][0] = 0.0;                                 D[1][1] = 0.0;
    }
    
}

void grt_get_layer_D22(const MODEL1D_STATE *mstat, const size_t iy, cplx_t D[2][2])
{
    cplx_t k = mstat->k;
    cplx_t a = mstat->omega * mstat->eta[iy];
    cplx_t b = mstat->omega * mstat->etb[iy];
    cplx_t mu = mstat->mu[iy];
    cplx_t kb2 = GRT_SQUARE(mstat->omega) * mstat->sb2[iy];
    real_t rho = mstat->mod1d->Rho[iy];
    cplx_t Omg;
    if(! mstat->mod1d->isLiquid[iy]){
        Omg = k*k - 0.5*kb2;
        D[0][0] = 2*mu*Omg;     D[0][1] = -2*k*mu*b;
        D[1][0] = -2*k*mu*a;    D[1][1] = 2*mu*Omg;
    } else {
        D[0][0] = - rho * GRT_SQUARE(mstat->omega);    D[0][1] = 0.0;
        D[1][0] = 0.0;                                 D[1][1] = 0.0;
    }
}

void grt_get_layer_T(const MODEL1D_STATE *mstat, const size_t iy, bool inverse, cplx_t T[2][2])
{
    // 液体层不应该使用该函数
    if(mstat->mod1d->isLiquid[iy]){
        GRTRaiseError("Wrong execution.");
    }

    cplx_t k = mstat->k;
    if(k == 0.0){
        GRTRaiseError("The SH layer matrix requires a nonzero horizontal wavenumber.");
    }
    cplx_t b = mstat->omega * mstat->etb[iy];
    cplx_t mu = mstat->mu[iy];

    if( ! inverse ){
        T[0][0] = k;         T[0][1] = k;
        T[1][0] = mu*k*b;    T[1][1] = - mu*k*b;
    } else{
        T[0][0] = mu*b;    T[0][1] = 1;
        T[1][0] = mu*b;    T[1][1] = - 1;
        for(int i=0; i<2; ++i){
            for(int j=0; j<2; ++j){
                T[i][j] *= 1/(2*mu*k*b);
            }
        }
    }
}
