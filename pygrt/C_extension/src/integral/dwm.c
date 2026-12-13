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

#include "grt/integral/dwm.h"
#include "grt/integral/kernel.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/iostats.h"
#include "grt/common/model.h"
#include "grt/common/const.h"


/**
 * 处理单力源静态解以及 启用 DCM 时单力源的动态解和静态解
 * 累加梯形积分的左端点，只需单力源的位移项，两个方向的空间导数均为零
 *
 * @param[in]      mstat       模型状态
 * @param[in]      is_static   是否为静态解
 * @param[in]      rs          震中距数组
 * @param[in,out]  K           波数积分结果
 */
static void add_zero_endpoint(const MODEL1D_STATE *mstat, bool is_static, const real_t *rs, K_INTEG *K)
{
    const MODEL1D *mod1d = mstat->mod1d;
    const int vf = GRT_SRC_M_VF_INDEX;
    const int hf = GRT_SRC_M_HF_INDEX;

    // 动态核在零点有限，静态解有刚性边界时位移也有限
    real_t psv = 0.0, sh = 0.0;
    if(is_static && (mod1d->topbound != GRT_BOUND_RIGID) && (mod1d->botbound != GRT_BOUND_RIGID)){
        // k -> 0 时各有限层的 kh -> 0，只剩上下半空间，自由边界对应的刚度为零
        // q+w 和 q-w 分别对应两侧相加的刚度 mu1+mu2*delta2 和 mu2+mu1*delta1
        size_t last = mod1d->n - 1;
        real_t mu1 = 0.0, mu2 = 0.0;
        if(mod1d->topbound == GRT_BOUND_HALFSPACE){
            mu1 = creal(mstat->mu[0]);
        }
        if(mod1d->botbound == GRT_BOUND_HALFSPACE){
            mu2 = creal(mstat->mu[last]);
        }
        real_t mus = creal(mstat->mu[mod1d->isrc]);
        if(mu1 + mu2 == 0.0){
            GRTRaiseError("The static force response is singular at k=0 with two free boundaries.");
        }
        // 已在积分外提出 1/(4*pi*mus)，这里仅取 lim(k*w0) = lim(k*q1) 和 lim(k*v1)
        psv = 0.5*mus * (1.0/(mu1 + mu2*creal(mstat->delta[last])) + 1.0/(mu2 + mu1*creal(mstat->delta[0])));
        sh = -2.0*mus / (mu1 + mu2);
    } else if(!K->applyDCM){
        return;
    }

    for(size_t ir = 0; ir < K->nr; ++ir){
        if((mod1d->depsrc == mod1d->deprcv) && GRT_IS_ZERO(rs[ir])){
            continue;
        }
        cplx_t w0 = psv, q1 = psv, v1 = sh;
        // DCM 的力源扣除项为 C/k，零点直接减 C，r=0 时沿用原积分
        if(K->applyDCM && !GRT_IS_ZERO(rs[ir])){
            w0 -= K->kmax * K->QWV_kmax[vf][1];
            q1 -= K->kmax * K->QWV_kmax[hf][0];
            v1 -= K->kmax * K->QWV_kmax[hf][2];
        }
        // 梯形端点取半权，J0(0) = 1，J1(x)/x -> 1/2
        K->sumJ[ir][vf][2] += 0.5 * w0;
        K->sumJ[ir][hf][0] += 0.5 * q1;
        K->sumJ[ir][hf][1] -= 0.25 * (q1 + v1);
        K->sumJ[ir][hf][3] -= 0.5 * v1;
    }
}


real_t grt_discrete_integ(
    MODEL1D_STATE *mstat, real_t dk, real_t kmax, real_t keps,
    size_t nr, real_t *rs, K_INTEG *K, FILE *fstats[2], GRT_KernelFunc kerfunc)
{
    if(kmax <= 0.0){
        return 0.0;
    }
    size_t n = ceil(kmax / dk);

    real_t k = 0.0;
    bool *done = GRT_SAFE_CALLOC(nr, sizeof(bool));
    bool save_raw = false;
    if(K->applyDCM){
        for(size_t ir = 0; ir < nr; ++ir){
            if(GRT_IS_ZERO(rs[ir])){
                save_raw = true;
                break;
            }
        }
    }

    add_zero_endpoint(mstat, kerfunc == grt_static_kernel, rs, K);
    for(size_t ik = 1; ik <= n; ++ik){
        k = ik*dk;

        // DCM 已预先计算上限处的核函数
        if(K->applyDCM && (k == K->kmax)){
            memcpy(K->QWV, K->QWV_kmax, sizeof(cplxChnlGrid));
            if(K->calc_upar){
                memcpy(K->QWVz, K->QWVz_kmax, sizeof(cplxChnlGrid));
            }
        } else {
            kerfunc(mstat, k, K->QWV, K->calc_upar, K->QWVz);
            if(mstat->stats == GRT_INVERSE_FAILURE){
                goto BEFORE_RETURN;
            }
        }

        if(fstats != NULL && fstats[0] != NULL){
            grt_write_stats(fstats[0], k, K->calc_upar ? K->QWVz : K->QWV);
        }

        // r=0 的 DCM 以及 SAFIM 的左端点需要扣除前的值
        if(save_raw || (ik == n)){
            memcpy(K->QWV_raw, K->QWV, sizeof(cplxChnlGrid));
            if(K->calc_upar){
                memcpy(K->QWVz_raw, K->QWVz, sizeof(cplxChnlGrid));
            }
        }

        if(K->applyDCM){
            grt_int_dcm_revision(K->kmax, k, K->QWV, K->QWV_kmax, K->calc_upar, K->QWVz, K->QWVz_kmax);
        }
        if(fstats != NULL && fstats[1] != NULL){
            grt_write_stats(fstats[1], k, K->calc_upar ? K->QWVz : K->QWV);
        }

        bool all_done = true;
        for(size_t ir = 0; ir < nr; ++ir){
            if(done[ir]){
                continue;
            }
            // 震源与接收点重合时格林函数奇异
            if((mstat->mod1d->depsrc == mstat->mod1d->deprcv) && GRT_IS_ZERO(rs[ir])){
                continue;
            }

            // r=0 时跳过 DCM，位移和空间导数共用未扣除的核函数
            const cplx_t (*QWV)[GRT_CHANNEL_NUM] = K->QWV;
            const cplx_t (*QWVz)[GRT_CHANNEL_NUM] = K->QWVz;
            if(save_raw && GRT_IS_ZERO(rs[ir])){
                QWV = K->QWV_raw;
                QWVz = K->QWVz_raw;
            }

            GRT_BESSEL_COEF coef;
            grt_bessel_coef(k, rs[ir], K->calc_upar, &coef);
            grt_int_Pk_coef(&coef, QWV, false, K->SUM);
            done[ir] = (ik == n) || ((keps > 0.0) && grt_integ_converged(K->SUM, K->sumJ[ir], keps));
            all_done = all_done && done[ir];

            // 位移和空间导数使用同一收敛判据，右端点取半权
            real_t w = done[ir] ? 0.5 : 1.0;
            GRT_LOOP_IntegGrid(im, v){
                K->sumJ[ir][im][v] += w * K->SUM[im][v];
            }
            if(K->calc_upar){
                grt_int_Pk_coef(&coef, QWVz, false, K->SUM);
                GRT_LOOP_IntegGrid(im, v){
                    K->sumJz[ir][im][v] += w * K->SUM[im][v];
                }
                grt_int_Pk_coef(&coef, QWV, true, K->SUM);
                GRT_LOOP_IntegGrid(im, v){
                    K->sumJr[ir][im][v] += w * K->SUM[im][v];
                }
            }
        }
        if(all_done){
            break;
        }
    }

    BEFORE_RETURN:
    GRT_SAFE_FREE_PTR(done);
    return k;
}
