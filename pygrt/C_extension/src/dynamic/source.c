/**
 * @file   source.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 爆炸源、垂直力源、水平力源和剪切源的震源系数，参考：
 *             1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.  
 *
 */

/*
 * 震源系数见公式(4.6.6), (4.6.15), (4.6.21,26), (4.8.34)
 *
 * z 轴向下为正，震源辐射方向 s 取上行 U 为 -1，下行 D 为 +1
 * 以此方向约定，沿 z 求导时，P 波和 S 波的指数因子分别乘以 -s*a 和 -s*b
 *
 * 固体层中，记震源向上、向下辐射的 P-SV 垂直波函数系数为 f_U, f_D，暂不计波数积分测度 k
 * 由公式(5.2.19-20)，换基后的震源系数为单向位移 u_U = D11 f_U, u_D = D12 f_D
 *
 *   [ q_U ]   [ k   b ] [  P_U ]      [ q_D ]   [  k  -b ] [  P_D ]
 *   [ w_U ] = [ a   k ] [ SV_U ]      [ w_D ] = [ -a   k ] [ SV_D ]
 *
 * 例如垂直力源 f_U = (1, -k/b)^T, f_D = (-1, -k/b)^T，
 * 得 q_U = q_D = 0, w_U = w_D = a - k^2/b = -detA/b，其中 detA = k^2 - a*b
 *
 * 令 ka2 = (omega/Vp)^2, kb2 = (omega/Vs)^2, xi2 = ka2/kb2, G = detA/kb2, H = 2*G-1
 * 将积分测度 k 并入单力源系数后，垂直力源的垂向位移系数变为 -kb2*G*k/b
 * 同理，从各类固体震源的单向位移系数中提出震源层的公共因子 kb2，得到
 *
 *            q_s/kb2         w_s/kb2      v_s/kb2
 *   EX       xi2*k/a          -s*xi2         0
 *   VF          0             -G*k/b         0
 *   HF       -G*k/a             0           k/b
 *   DD   (2*xi2-3*G)*k/a     -2*s*xi2        0
 *   DS          s             H*k/b         -s
 *   SS       -G*k/a             0           k/b
 *
 * 固定频率时，kb2 与水平波数 k 无关，可移到积分外与格林函数的前置系数合并
 *
 *   -kb2/(4*pi*rho*omega^2) = -1/(4*pi*mu)
 *
 * 液体源仍用 P 波势，不作此归一化
 *
 * 位移和应力间断取震源下侧减上侧，由未提出 kb2 且未并入积分测度的震源系数得到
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
 */

#include <string.h>

#include "grt/dynamic/source.h"

// 震源间断的分量顺序与状态向量一致
enum { DQ, DW, DSIGMA, DTAU };
enum { DV, DTAU_L };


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


void grt_source_coef(const MODEL1D_STATE *mstat, cplxChnlGrid src_coefD, cplxChnlGrid src_coefU)
{
    size_t isrc = mstat->mod1d->isrc;
    const MODEL1D_LAYER_STATE *lay = &mstat->layers[isrc];
    cplx_t k = mstat->k;
    cplx_t a = lay->a;

    memset(src_coefD, 0, sizeof(cplxChnlGrid));
    memset(src_coefU, 0, sizeof(cplxChnlGrid));

    if(mstat->mod1d->isLiquid[isrc]){
        // 液体只保留 P 波势，单力源已乘测度 k
        cplx_t ka2 = lay->ka2;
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

    // 固体直接计算提出 kb2 后的单向位移，k=0 时仍沿用同一组公式
    cplx_t xi2 = lay->xi2;
    cplx_t G = lay->G;
    cplx_t k_over_a = k/a;
    cplx_t k_over_b = k/lay->b;

    // 上下行同号的分量
    src_coefD[GRT_SRC_M_EX_INDEX][0] = src_coefU[GRT_SRC_M_EX_INDEX][0] = xi2*k_over_a;
    src_coefD[GRT_SRC_M_VF_INDEX][1] = src_coefU[GRT_SRC_M_VF_INDEX][1] = -G*k_over_b;
    src_coefD[GRT_SRC_M_HF_INDEX][0] = src_coefU[GRT_SRC_M_HF_INDEX][0] = -G*k_over_a;
    src_coefD[GRT_SRC_M_HF_INDEX][2] = src_coefU[GRT_SRC_M_HF_INDEX][2] = k_over_b;
    src_coefD[GRT_SRC_M_DD_INDEX][0] = src_coefU[GRT_SRC_M_DD_INDEX][0] = (2.0*xi2 - 3.0*G)*k_over_a;
    src_coefD[GRT_SRC_M_DS_INDEX][1] = src_coefU[GRT_SRC_M_DS_INDEX][1] = lay->H*k_over_b;
    src_coefD[GRT_SRC_M_SS_INDEX][0] = src_coefU[GRT_SRC_M_SS_INDEX][0] = -G*k_over_a;
    src_coefD[GRT_SRC_M_SS_INDEX][2] = src_coefU[GRT_SRC_M_SS_INDEX][2] = k_over_b;

    // 上下行反号的分量，沿 z 轴向下为正
    for(int s = WAVE_UP; s <= WAVE_DOWN; s += 2){
        cplx_t (*src)[GRT_CHANNEL_NUM] = (s == WAVE_UP) ? src_coefU : src_coefD;
        src[GRT_SRC_M_EX_INDEX][1] = -s*xi2;
        src[GRT_SRC_M_DD_INDEX][1] = -2.0*s*xi2;
        src[GRT_SRC_M_DS_INDEX][0] =  s;
        src[GRT_SRC_M_DS_INDEX][2] = -s;
    }
}
