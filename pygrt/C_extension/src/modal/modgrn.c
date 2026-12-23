/**
 * @file   modgrn.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-08
 * 
 * 根据频散结果计算面波解
 *   
 *                 
 */

#include <string.h>

#include "grt/modal/modgrn.h"
#include "grt/dynamic/source.h"
#include "grt/modal/secular.h"
#include "grt/modal/energy.h"
#include "grt/modal/modal_util.h"


void grt_modsum_grn_Rayl(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_RAYL_DIM], const cplx_t (*wave_above)[GRT_RAYL_DIM],
    const cplx_t *egyint, const size_t iw, GRNSPEC *grn)
{
    // 注意模型中并未插入震源层和接收层
    size_t isrc = mstat->mod1d->isrc;
    size_t ircv = mstat->mod1d->ircv;

    real_t eigenK = creal(mstat->k);

    // 震源层物性参数
    real_t src_rho = mstat->mod1d->Rho[isrc];
    // 构造所需的震源系数
    cplx_t fcoef[GRT_SRC_M_NUM][GRT_RAYL_DIM] = {0};
    grt_source_jump_PSV(mstat, isrc, fcoef);

    // 计算震源处的本征函数
    cplx_t src_eigenfn[4] = {0};
    grt_get_eigenfn_single_depth_Rayl(mstat, wave_below, wave_above, mstat->mod1d->depsrc, isrc, src_eigenfn, NULL);

    // 构造公式中的 Fm^R 项
    cplx_t F_item[GRT_SRC_M_NUM] = {0};
    for(int i = 0; i < GRT_SRC_M_NUM; ++i){
        F_item[i] =   fcoef[i][0]*src_eigenfn[3] + fcoef[i][1]*src_eigenfn[2]
                    - fcoef[i][2]*src_eigenfn[1] - fcoef[i][3]*src_eigenfn[0];
    }

    // 计算接收处的本征函数
    cplx_t rcv_eigenfn[4] = {0};
    cplx_t rcv_eigenfn_z[4] = {0};
    grt_get_eigenfn_single_depth_Rayl(mstat, wave_below, wave_above, mstat->mod1d->deprcv, ircv,
                                      rcv_eigenfn, grn->calc_upar ? rcv_eigenfn_z : NULL);

    // 计算该频点、该本征值下的频谱
    cplx_t i_m[GRT_MORDER_MAX+1] = {1.0, I, -1.0};
    cplx_t dom = grt_modal_denominator(GRT_DISPERSION_RAYL, eigenK, egyint);
    cplx_t wcoef, qcoef;
    cplx_t wcoefz, qcoefz;
    for(int im = 0; im < GRT_SRC_M_NUM; ++im){
        int modr = GRT_SRC_M_ORDERS[im];
        // Rayleigh 波仅考虑 q, w 项
        
        cplx_t aa = - 1.0/(4.0*src_rho*GRT_SQUARE(mstat->omega));

        // Z  
        wcoef = rcv_eigenfn[1] * i_m[modr] * F_item[im] / dom * aa;
        wcoefz = rcv_eigenfn_z[1] * i_m[modr] * F_item[im] / dom * aa;
        // R
        qcoef = I * rcv_eigenfn[0] * i_m[modr] * F_item[im] / dom * aa;
        qcoefz = I * rcv_eigenfn_z[0] * i_m[modr] * F_item[im] / dom * aa;

        for(size_t ir = 0; ir < grn->nr; ++ir){
            // 草稿推导有误？似乎应该使用 H^(2)(kr)
            cplx_t ekr = sqrt(2.0 / (PI*eigenK*grn->rs[ir])) * exp( - I * (eigenK*grn->rs[ir] + QUARTERPI));
            
            grn->u[ir][im][0][iw] += wcoef * ekr;
            grn->u[ir][im][1][iw] += - qcoef * ekr;
            if(grn->calc_upar){
                grn->uiz[ir][im][0][iw] += wcoefz * ekr;
                grn->uiz[ir][im][1][iw] += - qcoefz * ekr;

                cplx_t ekrr = - eigenK * ekr * I;
                grn->uir[ir][im][0][iw] += wcoef * ekrr;
                grn->uir[ir][im][1][iw] += - qcoef * ekrr;
            }
        }
    }

}



void grt_modsum_grn_Love(
    const MODEL1D_STATE *mstat, const cplx_t (*wave_below)[GRT_LOVE_DIM], const cplx_t (*wave_above)[GRT_LOVE_DIM],
    const cplx_t *egyint, const size_t iw, GRNSPEC *grn)
{
    // 注意模型中并未插入震源层和接收层
    size_t isrc = mstat->mod1d->isrc;
    size_t ircv = mstat->mod1d->ircv;
    if(mstat->mod1d->isLiquid[isrc] || mstat->mod1d->isLiquid[ircv]){
        return;
    }

    real_t eigenK = creal(mstat->k);

    // 震源层物性参数
    real_t src_rho = mstat->mod1d->Rho[isrc];
    cplx_t fcoef[GRT_SRC_M_NUM][GRT_LOVE_DIM];
    grt_source_jump_SH(mstat, isrc, fcoef);

    // 计算震源处的本征函数
    cplx_t src_eigenfn[4];
    grt_get_eigenfn_single_depth_Love(mstat, wave_below, wave_above, mstat->mod1d->depsrc, isrc, src_eigenfn, NULL);

    // 构造公式中的 Fm^L 项
    cplx_t F_item[GRT_SRC_M_NUM] = {0};
    for(int i = 0; i < GRT_SRC_M_NUM; ++i){
        F_item[i] = fcoef[i][0]*src_eigenfn[1] - fcoef[i][1]*src_eigenfn[0];
    }

    // 计算接收处的本征函数
    cplx_t rcv_eigenfn[4] = {0};
    cplx_t rcv_eigenfn_z[4] = {0};
    grt_get_eigenfn_single_depth_Love(mstat, wave_below, wave_above, mstat->mod1d->deprcv, ircv,
                                      rcv_eigenfn, grn->calc_upar ? rcv_eigenfn_z : NULL);

    // 计算该频点、该本征值下的频谱
    cplx_t i_m[GRT_MORDER_MAX+1] = {1.0, I, -1.0};
    cplx_t dom = grt_modal_denominator(GRT_DISPERSION_LOVE, eigenK, egyint);
    cplx_t vcoef;
    cplx_t vcoefz;
    for(int im = 0; im < GRT_SRC_M_NUM; ++im){
        int modr = GRT_SRC_M_ORDERS[im];
        // Love 波仅考虑 v 项
        if(modr == 0)  continue;
        
        cplx_t aa = - 1.0/(4.0*src_rho*GRT_SQUARE(mstat->omega));

        // T
        vcoef = I * rcv_eigenfn[0] * i_m[modr] * F_item[im] / dom * aa;
        vcoefz = I * rcv_eigenfn_z[0] * i_m[modr] * F_item[im] / dom * aa;

        for(size_t ir = 0; ir < grn->nr; ++ir){
            // 草稿推导有误？似乎应该使用 H^(2)(kr)
            cplx_t ekr = sqrt(2.0 / (PI*eigenK*grn->rs[ir])) * exp( - I * (eigenK*grn->rs[ir] + QUARTERPI));
            grn->u[ir][im][2][iw] += vcoef * ekr;
            if(grn->calc_upar){
                grn->uiz[ir][im][2][iw] += vcoefz * ekr;
                
                cplx_t ekrr = - eigenK * ekr * I;
                grn->uir[ir][im][2][iw] += vcoef * ekrr;
            }
        }
    }

}

void grt_modsum_grn(
    const MODEL1D_STATE *mstat, const DISPER_TYPE wtype, const size_t ncols, 
    const cplx_t (*wave_below)[ncols], const cplx_t (*wave_above)[ncols],
    const cplx_t *egyint, const size_t iw, GRNSPEC *grn)
{
    if(wtype == GRT_DISPERSION_RAYL && ncols == GRT_RAYL_DIM){
        grt_modsum_grn_Rayl(mstat, wave_below, wave_above, egyint, iw, grn);
    } 
    else if(wtype == GRT_DISPERSION_LOVE && ncols == GRT_LOVE_DIM) {
        grt_modsum_grn_Love(mstat, wave_below, wave_above, egyint, iw, grn);
    }
    else {
        GRTRaiseError("Wrong execution.");
    }

    // 对一些特殊情况的修正
    // 当震源和场点均位于地表时，可理论验证DS分量恒为0，这里直接赋0以避免后续的精度干扰
    if(mstat->mod1d->topbound == GRT_BOUND_FREE && GRT_SAME_DEPTH(mstat->mod1d->depsrc, 0.0) && GRT_SAME_DEPTH(mstat->mod1d->deprcv, 0.0))
    {
        for(size_t ir = 0; ir < grn->nr; ++ir){
            for(int c = 0; c < GRT_CHANNEL_NUM; ++c){
                grn->u[ir][GRT_SRC_M_DS_INDEX][c][iw] = 0.0;
                if(grn->calc_upar){
                    grn->uiz[ir][GRT_SRC_M_DS_INDEX][c][iw] = 0.0;
                    grn->uir[ir][GRT_SRC_M_DS_INDEX][c][iw] = 0.0;
                }
            }
        }
    }
}


void grt_modsum_grn_spec(MODEL1D *mod1d, const DISPER_TYPE wtype, EIGENFN_INFO *eigfnmet, GRNSPEC *grn)
{
    grt_prepare_eigenfn_iref(mod1d, eigfnmet, true);

    size_t nlay = mod1d->n;

    // Rayleigh or Love
    const int ncols = (wtype == GRT_DISPERSION_RAYL)? GRT_RAYL_DIM : GRT_LOVE_DIM;

    // 频散文件只含正频率，直接写入对应的 FFT 频点，零频保持为零
    #pragma omp parallel for schedule(guided) default(shared)
    for(size_t iw = 0; iw < eigfnmet->nf; ++iw){
        MODEL1D_STATE *local_mstat = grt_init_mod1d_state(mod1d);

        size_t fft_iw = round(eigfnmet->freqs[iw] / grn->freqs[1]);
        real_t omega = PI2*eigfnmet->freqs[iw];
        EIGENV *eigv = eigfnmet->eigv + iw;
        
        grt_update_mod1d_state_omega(local_mstat, omega, true);
        
        // 同一频率的各阶模态复用界面振幅数组，末行是半空间的零占位
        cplx_t (*wave_below)[ncols] = GRT_SAFE_CALLOC(nlay, sizeof(*wave_below));
        cplx_t (*wave_above)[ncols] = GRT_SAFE_CALLOC(nlay+1, sizeof(*wave_above));
        for(size_t ic = 0; ic < eigv->n; ++ic){
            real_t cphase = eigv->c_roots[ic];

            size_t iref = eigv->c_roots_iref[ic];

            grt_recover_mode(local_mstat, wtype, ncols, cphase, iref, wave_below, wave_above);

            // 计算能量积分
            grt_energy_integrals(
                local_mstat, eigfnmet->wtype, ncols, 
                wave_below, wave_above, eigfnmet, &eigfnmet->eigfn[iw][ic]);

            // 计算面波格林函数
            grt_modsum_grn(
                local_mstat, eigfnmet->wtype, ncols, 
                wave_below, wave_above, eigfnmet->eigfn[iw][ic].egyint,
                fft_iw, grn);
        }

        GRT_SAFE_FREE_PTR(wave_below);
        GRT_SAFE_FREE_PTR(wave_above);
        grt_free_mod1d_state(local_mstat);
    }
}
