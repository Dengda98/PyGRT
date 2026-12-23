/**
 * @file   source.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 以下代码实现的是 震源系数————爆炸源，垂直力源，水平力源，剪切源， 参考：
 *             1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.  
 *
 */

/*
 * 震源系数见公式(4.6.6), (4.6.15), (4.6.21,26), (4.8.34)
 *
 * 固体层中，记震源向上、向下辐射的 P-SV 垂直波函数系数为 f_U, f_D，暂不计波数积分测度 k
 * 由公式(5.2.19-20)，换基后的震源系数为单向位移 u_U = D11 f_U, u_D = D12 f_D
 *
 *   [ q_U ]   [ k   b ] [  P_U ]      [ q_D ]   [  k  -b ] [  P_D ]
 *   [ w_U ] = [ a   k ] [ SV_U ]      [ w_D ] = [ -a   k ] [ SV_D ]
 *
 * 例如垂直力源 f_U = (1, -k/b)^T, f_D = (-1, -k/b)^T，
 * 得 q_U = q_D = 0, w_U = w_D = a - k^2/b = -detA/b
 * 大慢度下 a 与 k^2/b 接近，利用下式可避免相消
 *
 *   detA = k^2 - a*b = (ka2 + kb2 + d^2)/2,    d = a - b = (kb2 - ka2)/(a + b)
 *   ka2 = (omega/Vp)^2,    kb2 = (omega/Vs)^2
 *
 * 位移和应力间断由同一组垂直波函数系数得到，取震源下侧减上侧
 *
 *   J = (dq,dw,dsigma,dtau)^T
 *
 *       [ D11  D12 ] [ -f_U ]         [ -u_U ]
 *   J = [ D21  D22 ] [  f_D ] = D_u   [  u_D ]
 *
 * 例如爆炸源 f_U = f_D = (ka2/a, 0)^T，
 * 取 D 的第 3 列减第 1 列，再乘 ka2/a，得到 J = (0, -2*ka2, 0, -4*mu*k*ka2)^T
 *
 * SH 波由公式(5.2.21-22)取 v_s = k*SH_s，位移和应力间断为
 *
 *     [ dv     ]   [  1   1 ] [ -v_U ]
 *     [ dtau_L ] = [  Z  -Z ] [  v_D ]     Z = mu*b
 *
 * 波数积分中，垂直力和水平力的上下行系数另乘测度 k，间断量仍保留原式
 */

#include <string.h>

#include "grt/dynamic/source.h"

// 震源间断的分量顺序与状态向量一致
enum { DQ, DW, DSIGMA, DTAU };
enum { DV, DTAU_L };


void grt_source_coef(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    memset(src_coefD, 0, sizeof(cplxChnlGrid));
    memset(src_coefU, 0, sizeof(cplxChnlGrid));

    grt_source_coef_PSV(mstat, src_coefD, src_coefU);
    grt_source_coef_SH(mstat, src_coefD, src_coefU);
}


void grt_source_jump_PSV(const MODEL1D_STATE *mstat, size_t iy, cplx_t jump[GRT_SRC_M_NUM][4])
{
    cplx_t k = mstat->k;
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    cplx_t ka2 = lay->ka2;
    cplx_t kb2 = lay->kb2;
    cplx_t mu = lay->mu;

    memset(jump, 0, GRT_SRC_M_NUM*4*sizeof(cplx_t));

    // 爆炸源，液体中只有法向位移间断
    jump[GRT_SRC_M_EX_INDEX][DW]     = -2.0*ka2;
    if(mstat->mod1d->isLiquid[iy]){
        return;
    }
    jump[GRT_SRC_M_EX_INDEX][DTAU]   = -4.0*mu*k*ka2;

    // 垂直力和水平力分别引起法向应力和切向应力间断
    jump[GRT_SRC_M_VF_INDEX][DSIGMA] =  2.0*mu*kb2;
    jump[GRT_SRC_M_HF_INDEX][DTAU]   =  2.0*mu*kb2;

    // 剪切位错，依次为 m=0, 1, 2
    jump[GRT_SRC_M_DD_INDEX][DW]     = -4.0*ka2;
    jump[GRT_SRC_M_DD_INDEX][DTAU]   =  2.0*mu*k*(3.0*kb2 - 4.0*ka2);
    jump[GRT_SRC_M_DS_INDEX][DQ]     =  2.0*kb2;
    jump[GRT_SRC_M_SS_INDEX][DTAU]   =  2.0*mu*k*kb2;
}


void grt_source_jump_SH(const MODEL1D_STATE *mstat, size_t iy, cplx_t jump[GRT_SRC_M_NUM][2])
{
    memset(jump, 0, GRT_SRC_M_NUM*2*sizeof(cplx_t));
    if(mstat->mod1d->isLiquid[iy]){
        return;
    }

    const MODEL1D_LAYER_STATE *lay = &mstat->layers[iy];
    cplx_t shear = -2.0*lay->kb2;

    // 只有 DS 产生 SH 波的位移间断
    jump[GRT_SRC_M_HF_INDEX][DTAU_L] = shear*lay->mu;
    jump[GRT_SRC_M_DS_INDEX][DV]     = shear;
    jump[GRT_SRC_M_SS_INDEX][DTAU_L] = shear*lay->mu*mstat->k;
}


void grt_source_coef_PSV(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    size_t isrc = mstat->mod1d->isrc;
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[isrc];
    cplx_t k = mstat->k;
    cplx_t a = lay->a;
    cplx_t ka2 = lay->ka2;

    if(mstat->mod1d->isLiquid[isrc]){
        // 液体保留 P 波势，单力源已并入波数积分测度 k
        src_coefD[GRT_SRC_M_EX_INDEX][0] = src_coefU[GRT_SRC_M_EX_INDEX][0] = ka2/a;

        src_coefD[GRT_SRC_M_VF_INDEX][0] = -k;
        src_coefU[GRT_SRC_M_VF_INDEX][0] =  k;
        src_coefD[GRT_SRC_M_HF_INDEX][0] = src_coefU[GRT_SRC_M_HF_INDEX][0] = -k*k/a;

        src_coefD[GRT_SRC_M_DD_INDEX][0] = src_coefU[GRT_SRC_M_DD_INDEX][0] = (2.0*ka2 - 3.0*k*k)/a;
        src_coefD[GRT_SRC_M_DS_INDEX][0] =  2.0*k;
        src_coefU[GRT_SRC_M_DS_INDEX][0] = -2.0*k;
        src_coefD[GRT_SRC_M_SS_INDEX][0] = src_coefU[GRT_SRC_M_SS_INDEX][0] = -k*k/a;
        return;
    }

    cplx_t b = lay->b;
    cplx_t kb2 = lay->kb2;
    cplx_t detA = lay->D;

    // 爆炸源 EX
    src_coefD[GRT_SRC_M_EX_INDEX][0] = src_coefU[GRT_SRC_M_EX_INDEX][0] = k*ka2/a;
    src_coefD[GRT_SRC_M_EX_INDEX][1] = -ka2;
    src_coefU[GRT_SRC_M_EX_INDEX][1] =  ka2;

    // 垂直力源 VF 和水平力源 HF，已并入波数积分测度 k
    src_coefD[GRT_SRC_M_VF_INDEX][0] = src_coefU[GRT_SRC_M_VF_INDEX][0] = 0.0;
    src_coefD[GRT_SRC_M_VF_INDEX][1] = src_coefU[GRT_SRC_M_VF_INDEX][1] = -k*detA/b;

    src_coefD[GRT_SRC_M_HF_INDEX][0] = src_coefU[GRT_SRC_M_HF_INDEX][0] = -k*detA/a;
    src_coefD[GRT_SRC_M_HF_INDEX][1] = src_coefU[GRT_SRC_M_HF_INDEX][1] = 0.0;

    // 剪切位错 DD, m=0
    src_coefD[GRT_SRC_M_DD_INDEX][0] = src_coefU[GRT_SRC_M_DD_INDEX][0] = k*(2.0*ka2 - 3.0*detA)/a;
    src_coefD[GRT_SRC_M_DD_INDEX][1] = -2.0*ka2;
    src_coefU[GRT_SRC_M_DD_INDEX][1] =  2.0*ka2;

    // 剪切位错 DS, m=1
    // 2*detA - kb2 = ka2 + (a-b)^2，P 波临界点附近保留 lambda=0 时关于 a 的一阶项
    cplx_t cross = ka2 + lay->d*lay->d;
    if(cabs(a) < 0.5*cabs(b)){
        cross = 2.0*ka2 - kb2 + 2.0*a*lay->d;
    }
    src_coefD[GRT_SRC_M_DS_INDEX][0] =  kb2;
    src_coefU[GRT_SRC_M_DS_INDEX][0] = -kb2;
    src_coefD[GRT_SRC_M_DS_INDEX][1] = src_coefU[GRT_SRC_M_DS_INDEX][1] = k*cross/b;

    // 剪切位错 SS, m=2
    src_coefD[GRT_SRC_M_SS_INDEX][0] = src_coefU[GRT_SRC_M_SS_INDEX][0] = -k*detA/a;
    src_coefD[GRT_SRC_M_SS_INDEX][1] = src_coefU[GRT_SRC_M_SS_INDEX][1] = 0.0;
}


void grt_source_coef_SH(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    size_t isrc = mstat->mod1d->isrc;
    if(mstat->mod1d->isLiquid[isrc]){
        return;
    }

    const MODEL1D_LAYER_STATE *lay = &mstat->layers[isrc];
    cplx_t kb2 = lay->kb2;
    cplx_t k = mstat->k;

    // 爆炸源、垂直力源和 DD 不激发 SH 波
    src_coefD[GRT_SRC_M_EX_INDEX][2] = src_coefU[GRT_SRC_M_EX_INDEX][2] = 0.0;
    src_coefD[GRT_SRC_M_VF_INDEX][2] = src_coefU[GRT_SRC_M_VF_INDEX][2] = 0.0;
    src_coefD[GRT_SRC_M_DD_INDEX][2] = src_coefU[GRT_SRC_M_DD_INDEX][2] = 0.0;

    // 水平力源 HF 已并入波数积分测度 k，与 SS 的系数相同
    src_coefD[GRT_SRC_M_HF_INDEX][2] = src_coefU[GRT_SRC_M_HF_INDEX][2] = k*kb2/lay->b;
    src_coefD[GRT_SRC_M_SS_INDEX][2] = src_coefU[GRT_SRC_M_SS_INDEX][2] = k*kb2/lay->b;

    // 剪切位错 DS, m=1
    src_coefD[GRT_SRC_M_DS_INDEX][2] = -kb2;
    src_coefU[GRT_SRC_M_DS_INDEX][2] =  kb2;
}


void grt_source_coef_k0(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    grt_source_coef(mstat, src_coefD, src_coefU);

    // 提出积分测度 k 后只需恢复单力源的零波数极限
    size_t isrc = mstat->mod1d->isrc;
    if(mstat->mod1d->isLiquid[isrc]){
        src_coefD[GRT_SRC_M_VF_INDEX][0] = -1.0;
        src_coefU[GRT_SRC_M_VF_INDEX][0] =  1.0;
        return;
    }

    // k=0 时 detA = -a*b, kb2 = -b^2
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[isrc];
    src_coefD[GRT_SRC_M_VF_INDEX][1] = src_coefU[GRT_SRC_M_VF_INDEX][1] =  lay->a;
    src_coefD[GRT_SRC_M_HF_INDEX][0] = src_coefU[GRT_SRC_M_HF_INDEX][0] =  lay->b;
    src_coefD[GRT_SRC_M_HF_INDEX][2] = src_coefU[GRT_SRC_M_HF_INDEX][2] = -lay->b;
}
