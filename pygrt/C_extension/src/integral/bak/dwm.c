/**
 * @file   dwm.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 以下代码实现的是 使用离散波数法求积分，参考：
 * 
 *         1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.  
 *         2. Yao Z. X. and D. G. Harkrider. 1983. A generalized refelection-transmission coefficient 
 *               matrix and discrete wavenumber method for synthetic seismograms. BSSA. 73(6). 1685-1699
 * 
 */


#include <stdio.h> 
#include <stdlib.h>
#include <string.h>

#include "grt/integral/bak/bessel_coef.h"
#include "grt/integral/bak/dwm.h"
#include "grt/integral/bak/converg/converg.h"
#include "grt/integral/kernel.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/iostats.h"
#include "grt/common/model.h"
#include "grt/common/const.h"


/**
 * 累加当前波数下一个震中距的位移和空间导数
 *
 * @param[in,out]  K         积分状态
 * @param[in]      ir        震中距下标
 * @param[in]      r         震中距
 * @param[in]      k         当前波数
 * @param[in]      w         梯形积分权重
 */
static inline void accumulate_dwm(K_INTEG *K, size_t ir, real_t r, real_t k, real_t w)
{
    GRT_BESSEL_COEF coef;
    grt_bessel_coef(k, r, K->calc_upar, &coef);
    grt_accumulate_kernel(K, ir, &coef, w);
}


/**
 * 按实际参与积分的余核组装同组震中距共用的左端点项，外层统一乘 dk
 *
 * @param[in]   dk         波数步长
 * @param[in]   QWV0       含测度的位移余核的常数项
 * @param[in]   QWV1       含测度的位移余核的一次项系数
 * @param[in]   calc_upar  是否计算空间导数
 * @param[in]   QWVz1      含测度的深度导数余核的一次项系数
 * @param[out]  u          位移中与震中距无关的部分
 * @param[out]  uz         位移的深度导数
 * @param[out]  vfr        VFR 中 r 的系数，同时为径向导数
 * @param[out]  hfz        HFZ 中 r 的系数，同时为径向导数
 */
static void prepare_k0(
    real_t dk, const cplxChnlGrid QWV0, const cplxChnlGrid QWV1, bool calc_upar, const cplxChnlGrid QWVz1,
    cplxIntegGrid u, cplxIntegGrid uz, cplx_t *vfr, cplx_t *hfz)
{
    // J(0) 只保留 m=0 (EX, VF, DD) 的 Z 和 m=1 (HF, DS) 的 R、T，m=2 (SS) 全为零
    // 保留 R、T 各自的积分项及共用的近场项，供后续积分和 PTAM 使用
    GRT_BESSEL_COEF coef;
    grt_bessel_coef(0.0, 0.0, false, &coef);
    coef.moment_scale = 1.0;  // 左端点的展开系数已含测度 k
    real_t w = dk / 12.0;
    memset(u, 0, sizeof(cplxIntegGrid));
    grt_accumulate_term(&coef, QWV0, false, 0.5, u);
    grt_accumulate_term(&coef, QWV1, false, w,   u);

    // 仅单力源的位移余核在零点可能非零，J1(kr) 的一次项为 kr/2
    // VFR 对应 -q*J1，HFZ 对应 w*J1
    *vfr = -0.5 * w * QWV0[GRT_SRC_M_VF_INDEX][0];
    *hfz =  0.5 * w * QWV0[GRT_SRC_M_HF_INDEX][1];

    // 深度导数余核在零点恒为零，只需 Fz'(0)*J(0)
    if(calc_upar){
        memset(uz, 0, sizeof(cplxIntegGrid));
        grt_accumulate_term(&coef, QWVz1, false, w, uz);
    }
}


/**
 * 累加指定震中距的左端点贡献
 *
 * @param[in,out]  K     积分结果
 * @param[in]      ir    震中距下标
 * @param[in]      r     震中距
 * @param[in]      u     位移中与震中距无关的部分
 * @param[in]      uz    位移的深度导数
 * @param[in]      vfr   VFR 中 r 的系数
 * @param[in]      hfz   HFZ 中 r 的系数
 */
static void accumulate_k0(K_INTEG *K, size_t ir, real_t r, const cplxIntegGrid u, const cplxIntegGrid uz, cplx_t vfr, cplx_t hfz)
{
    grt_accumulate_grid(u, 1.0, K->sumJ[ir]);
    K->sumJ[ir][GRT_SRC_M_VF_INDEX][0] += r * vfr;
    K->sumJ[ir][GRT_SRC_M_HF_INDEX][2] += r * hfz;
    if(K->calc_upar){
        grt_accumulate_grid(uz, 1.0, K->sumJz[ir]);
        K->sumJr[ir][GRT_SRC_M_VF_INDEX][0] += vfr;
        K->sumJr[ir][GRT_SRC_M_HF_INDEX][2] += hfz;
    }
}


/** 保存当前波数的位移核和深度导数核，同组震中距共用 */
static inline void save_kernel(const K_INTEG *K, cplxChnlGrid QWV, cplxChnlGrid QWVz)
{
    memcpy(QWV, K->QWV, sizeof(cplxChnlGrid));
    if(K->calc_upar){
        memcpy(QWVz, K->QWVz, sizeof(cplxChnlGrid));
    }
}


/**
 * 三点后向差分 dk*F'(K) = (3*F_n - 4*F_{n-1} + F_{n-2})/2
 * 矩源对 k*F 求导，提出 k 后还需加上 dk*F(K)/K = F(K)/n
 *
 * @param[in]   F     末三个位移核或深度导数核，按波数从大到小排列
 * @param[in]   n     DWM 的子区间数
 * @param[out]  dF    乘以 dk 的核函数导数，含测度的导数
 */
static void kernel_deriv_k(const cplxChnlGrid F[3], size_t n, cplxChnlGrid dF)
{
    GRT_LOOP_ChnlGrid(im, c){
        real_t w = GRT_SRC_M_INDEX_IS_FORCE(im) ? 1.5 : 1.5 + 1.0/n;
        dF[im][c] = 0.5*F[2][im][c] - 2.0*F[1][im][c] + w*F[0][im][c];
    }
}


/**
 * 右端点修正 -dk^2*(F'*J + F*J')/12，外层统一乘 dk
 *
 * @param[in,out]  K       积分结果
 * @param[in]      ir      震中距下标
 * @param[in]      r       震中距
 * @param[in]      k       右端点波数
 * @param[in]      dk      波数步长
 * @param[in]      QWV     末点位移核
 * @param[in]      QWVz    末点深度导数核
 * @param[in]      dQWV    乘以 dk 的位移核波数导数
 * @param[in]      dQWVz   乘以 dk 的深度导数核波数导数
 */
static void accumulate_right(
    K_INTEG *K, size_t ir, real_t r, real_t k, real_t dk,
    const cplxChnlGrid QWV, const cplxChnlGrid QWVz, const cplxChnlGrid dQWV, const cplxChnlGrid dQWVz)
{
    GRT_BESSEL_COEF coef, deriv;
    grt_bessel_coef_dk(k, r, K->calc_upar, &coef, &deriv);
    grt_accumulate_term(&coef,  dQWV, false, -1.0/12.0, K->sumJ[ir]);
    grt_accumulate_term(&deriv, QWV,  false, -dk/12.0,  K->sumJ[ir]);
    if(K->calc_upar){
        grt_accumulate_term(&coef,  dQWVz, false, -1.0/12.0, K->sumJz[ir]);
        grt_accumulate_term(&deriv, QWVz,  false, -dk/12.0,  K->sumJz[ir]);
        grt_accumulate_term(&coef,  dQWV,  true,  -1.0/12.0, K->sumJr[ir]);
        grt_accumulate_term(&deriv, QWV,   true,  -dk/12.0,  K->sumJr[ir]);
    }
}


real_t grt_discrete_integ(
    MODEL1D_STATE *mstat, real_t dk, real_t kmax, bool correct_right,
    size_t nr, const real_t *rs, const GRT_CONVERG_METHODS *converg, K_INTEG *K, FILE *fstats[2], GRT_KernelFunc kerfunc)
{
    if(kmax <= 0.0){
        return 0.0;
    }
    const size_t n = round(kmax / dk);

    // 按震中距分为 r0 (r=0) 和 rp (r>0) 两组，源点与场点重合时跳过奇异点
    size_t ir0 = nr;       // 零震中距共用最后一个 r=0 的积分结果
    bool calc_rp = false;  // 是否要计算正震中距
    for(size_t ir = 0; ir < nr; ++ir){
        if(GRT_IS_ZERO(rs[ir])){
            ir0 = ir;
        } else {
            calc_rp = true;
        }
    }
    const bool calc_r0 = (ir0 < nr) && !GRT_SAME_DEPTH(mstat->mod1d->depsrc, mstat->mod1d->deprcv);
    if(!calc_r0 && !calc_rp){
        return 0.0;
    }

    // k=0 处解析展开含测度的原始核，再按与正波数相同的顺序扣除渐近项
    cplxChnlGrid QWV0, QWV1, QWVz1;
    cplxIntegGrid u, uz;
    cplx_t vfr, hfz;
    if(kerfunc == grt_static_kernel){
        grt_static_kernel_k0(mstat, QWV0, QWV1, K->calc_upar, QWVz1);
    } else {
        grt_kernel_k0(mstat, QWV0, QWV1, K->calc_upar, QWVz1);
    }
    grt_converg_modify_k0(converg, GRT_CONVERG_MASK_KERNEL_COMMON, QWV0, QWV1, K->calc_upar, QWVz1);
    if(calc_r0){
        prepare_k0(dk, QWV0, QWV1, K->calc_upar, QWVz1, u, uz, &vfr, &hfz);
        accumulate_k0(K, ir0, 0.0, u, uz, vfr, hfz);
    }
    if(calc_rp){
        grt_converg_modify_k0(converg, GRT_CONVERG_MASK_KERNEL_NONZERO, QWV0, QWV1, K->calc_upar, QWVz1);
        prepare_k0(dk, QWV0, QWV1, K->calc_upar, QWVz1, u, uz, &vfr, &hfz);
        for(size_t ir = 0; ir < nr; ++ir){
            if(!GRT_IS_ZERO(rs[ir])){
                accumulate_k0(K, ir, rs[ir], u, uz, vfr, hfz);
            }
        }
    }

    // 右端点差分需要三个采样点，只有 rp 组可能续接 PTAM
    const bool can_diff = n >= 3;
    const bool corr_r0  = can_diff && calc_r0;
    const bool corr_rp  = can_diff && calc_rp && correct_right;
    cplxChnlGrid QWV_r0[3], QWVz_r0[3];
    cplxChnlGrid QWV_rp[3], QWVz_rp[3];

    real_t k = 0.0;
    for(size_t ik = 1; ik <= n; ++ik){
        const size_t ik_back = n - ik;  // 从右端点倒数的采样下标，末点为 0
        real_t w = (ik == n) ? 0.5 : 1.0;
        k = (ik == n) ? kmax : ik*dk;
        kerfunc(mstat, k, K->QWV, K->calc_upar, K->QWVz);
        if(fstats != NULL && fstats[0] != NULL){
            grt_write_stats(fstats[0], k, K->calc_upar ? K->QWVz : K->QWV);
        }

        // 先用公共余核累加零震中距，再在原数组上扣除仅适用于非零震中距的项
        grt_converg_modify_kernel(converg, GRT_CONVERG_MASK_KERNEL_COMMON, k, K->QWV, K->calc_upar, K->QWVz);
        if(calc_r0){
            if(corr_r0 && ik_back < 3){
                save_kernel(K, QWV_r0[ik_back], QWVz_r0[ik_back]);
            }
            accumulate_dwm(K, ir0, 0.0, k, w);
        }
        if(calc_rp){
            grt_converg_modify_kernel(converg, GRT_CONVERG_MASK_KERNEL_NONZERO, k, K->QWV, K->calc_upar, K->QWVz);
            if(corr_rp && ik_back < 3){
                save_kernel(K, QWV_rp[ik_back], QWVz_rp[ik_back]);
            }
            for(size_t ir = 0; ir < nr; ++ir){
                if(!GRT_IS_ZERO(rs[ir])){
                    accumulate_dwm(K, ir, rs[ir], k, w);
                }
            }
        }
        if(fstats != NULL && fstats[1] != NULL){
            grt_write_stats(fstats[1], k, K->calc_upar ? K->QWVz : K->QWV);
        }
    }

    // 每组只求一次核函数导数，再按震中距组装右端点修正
    cplxChnlGrid dQWV, dQWVz;
    if(corr_r0){
        kernel_deriv_k(QWV_r0, n, dQWV);
        if(K->calc_upar){
            kernel_deriv_k(QWVz_r0, n, dQWVz);
        }
        accumulate_right(K, ir0, 0.0, kmax, dk, QWV_r0[0], QWVz_r0[0], dQWV, dQWVz);
    }
    if(corr_rp){
        kernel_deriv_k(QWV_rp, n, dQWV);
        if(K->calc_upar){
            kernel_deriv_k(QWVz_rp, n, dQWVz);
        }
        for(size_t ir = 0; ir < nr; ++ir){
            if(!GRT_IS_ZERO(rs[ir])){
                accumulate_right(K, ir, rs[ir], kmax, dk, QWV_rp[0], QWVz_rp[0], dQWV, dQWVz);
            }
        }
    }

    // 将同一份积分结果回填到其余零震中距
    if(calc_r0){
        for(size_t ir = 0; ir < ir0; ++ir){
            if(!GRT_IS_ZERO(rs[ir])){
                continue;
            }
            memcpy(K->sumJ[ir], K->sumJ[ir0], sizeof(cplxIntegGrid));
            if(K->calc_upar){
                memcpy(K->sumJz[ir], K->sumJz[ir0], sizeof(cplxIntegGrid));
                memcpy(K->sumJr[ir], K->sumJr[ir0], sizeof(cplxIntegGrid));
            }
        }
    }
    return k;
}
