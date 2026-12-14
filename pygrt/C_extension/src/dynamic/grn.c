/**
 * @file   grn.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 以下代码实现的是利用多种波数积分类方法计算理论地震图，参考：
 * 
 *         1. 姚振兴, 谢小碧. 2022/03. 理论地震图及其应用（初稿）.  
 *         2. Yao Z. X. and D. G. Harkrider. 1983. A generalized refelection-transmission coefficient 
 *               matrix and discrete wavenumber method for synthetic seismograms. BSSA. 73(6). 1685-1699
 * 
 */

#include <stdio.h> 
#include <sys/stat.h>
#include <errno.h>
#include <complex.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>

#include "grt/dynamic/grn.h"
#include "grt/dynamic/grnspec.h"
#include "grt/integral/kmax.h"
#include "grt/integral/integ_process.h"
#include "grt/integral/kernel.h"

#include "grt/common/const.h"
#include "grt/common/model.h"
#include "grt/common/search.h"
#include "grt/common/progressbar.h"


/**
 * 将计算好的复数形式的积分结果转化为频谱
 * 
 * @param[in]    iw             当前频率索引值
 * @param[in]    nr             震中距个数
 * @param[in]    coef           统一系数
 * @param[in]    sumJ            积分结果
 * @param[out]   u              三分量频谱
 */
static void recordin_GRN(size_t iw, size_t nr, cplx_t coef, cplxIntegGrid sumJ[nr], pcplxChnlGrid u[nr])
{
    // 局部变量，将某个频点的格林函数谱临时存放
    cplxChnlGrid *tmp_u = GRT_SAFE_CALLOC(nr, sizeof(*tmp_u));

    for(size_t ir=0; ir<nr; ++ir){
        grt_merge_Pk(sumJ[ir], tmp_u[ir]);

        GRT_LOOP_ChnlGrid(im, c){
            int modr = GRT_SRC_M_ORDERS[im];
            if(modr == 0 && GRT_ZRT_CODES[c] == 'T')  continue;

            u[ir][im][c][iw] = coef * tmp_u[ir][im][c];
        }
    }

    GRT_SAFE_FREE_PTR(tmp_u);
}



void grt_integ_grn_spec(MODEL1D *mod1d, K_INTEG_PROCESS *Kproc, GRNSPEC *grn, const bool print_log)
{
    // 刚性边界上只求位移时，直接返回零频谱，跳过频率循环和波数积分
    if(Kproc->applySAFIM && !grn->calc_upar && grt_is_rigid_receiver(mod1d)){
        for(size_t ir = 0; ir < grn->nr; ++ir){
            GRT_LOOP_ChnlGrid(im, c){
                memset(grn->u[ir][im][c], 0, grn->nf * sizeof(cplx_t));
            }
        }
        return;
    }

    // 程序运行开始时间
    struct timeval begin_t;
    gettimeofday(&begin_t, NULL);

    const real_t Rho = mod1d->Rho[mod1d->isrc]; // 震源区密度
    const real_t fac = 1.0/(4.0*PI*Rho);

    // 进度条变量 
    int progress=0;

    // 记录每个频率的计算中是否有除0错误
    int *freq_invstats = GRT_SAFE_CALLOC(grn->nf2 + 1, sizeof(int));

    mod1d->omgref = PI2*grn->freqs[grn->nf2];
    // 只算零频格点时用复频率的模作参考，避免对数衰减律除以零
    if(mod1d->omgref == 0.0){
        mod1d->omgref = grn->wI;
    }

    // k0 是动态核函数搜索上限中的零频部分
    if(print_log){
        GRTRaiseInfo("depsrc = %.3e, deprcv = %.3e", mod1d->depsrc, mod1d->deprcv);
    }
    if(print_log && Kproc->cvgmet != K_INTEG_CONVERG_AUTO && Kproc->cvgmet != K_INTEG_CONVERG_REFUSE){
        GRTRaiseInfo("Manually set the %s.", GRT_EXPLAIN_CVGMETHOD(Kproc->cvgmet));
    }

    // 含液体模型仍默认跳过极低频点，可通过 +a 保留
    size_t nf1_valid = grn->nf1;
    if(mod1d->hasLiquid && !grn->keepAllFreq){
        while(nf1_valid <= grn->nf2){
            cplx_t omega = grn->freqs[nf1_valid]*PI2 - grn->wI*I;
            if(fabs(omega) >= 0.1)  break;

            if(print_log){
                GRTRaiseWarning("Skip low frequency (iw=%zu, freq=%.5e).",
                    nf1_valid, grn->freqs[nf1_valid]);
            }
            ++nf1_valid;
        }
    }
    if(nf1_valid > grn->nf2)  GRTRaiseError("NO VALID FREQUENCIES.");

    // 实际计算的频点数
    size_t nf_valid = grn->nf2 - nf1_valid + 1;

    // 频率omega循环
    // schedule语句可以动态调度任务，最大程度地使用计算资源
    #pragma omp parallel for schedule(guided) default(shared) 
    for(size_t iw = nf1_valid; iw <= grn->nf2; ++iw){
        real_t w = grn->freqs[iw]*PI2;     // 实频率
        cplx_t omega = w - grn->wI*I; // 复数频率 omega = w - i*wI

        // 每个频点独立选择收敛方法和统计文件
        K_INTEG_PROCESS __KPROC = *Kproc;  // 只需浅拷贝
        K_INTEG_PROCESS *local_Kproc = &__KPROC;

        MODEL1D_STATE *local_mstat = grt_init_mod1d_state(mod1d);

        // 将 omega 计入模型结构体
        grt_update_mod1d_state_omega(local_mstat, omega, false);

        // 计算核函数过程中是否有遇到除零错误
        freq_invstats[iw]=GRT_INVERSE_SUCCESS;

        // 如果深度一致，必须使用收敛算法
        if(local_Kproc->cvgmet == K_INTEG_CONVERG_AUTO && GRT_SAME_DEPTH(mod1d->depsrc, mod1d->deprcv)){
            local_Kproc->cvgmet = K_INTEG_CONVERG_DCM;
            local_Kproc->keps = 0.0;
        }

        // ===================================================================================
        //                          Wavenumber Integration
        // 先用搜索结果决定是否启用 DCM，积分时再按步长确定末点
        real_t kmax_ref = hypot(local_Kproc->k0, local_Kproc->ampk * w / local_Kproc->vmin);
        size_t ncount = 0;
        bool kmax_reaches_ref = false;
        if(local_Kproc->use_kmax_ref){
            local_Kproc->kmax = kmax_ref;
        } else {
            local_Kproc->kmax = grt_predict_kmax(local_mstat, grt_stable_kernel, local_Kproc->dk,
                w / local_Kproc->vmin, kmax_ref, &ncount);
            kmax_reaches_ref = (local_Kproc->cvgmet == K_INTEG_CONVERG_AUTO) && (local_Kproc->kmax >= kmax_ref);
            if(kmax_reaches_ref){
                local_Kproc->cvgmet = K_INTEG_CONVERG_DCM;
                local_Kproc->keps = 0.0;
            }
        }

        real_t dk = local_Kproc->dk;
        size_t nk = ceil(local_Kproc->kmax / dk) + 1;
        bool adjust_dk = (dk >= local_Kproc->kmax) || (!local_Kproc->use_kmax_ref && (nk < GRT_MIN_NK));
        if(adjust_dk && (local_Kproc->kmax > 0.0)){
            local_Kproc->dk = local_Kproc->kmax / GRT_MIN_NK;
        }
        // coef 必须用最终 dk（可能因 nk 下限被收紧）
        cplx_t coef = - local_Kproc->dk * fac / GRT_SQUARE(omega);

        // 确定收敛方法后再创建当前频率的积分记录文件
        bool needfstats = (grn->statsstr != NULL && grt_findElement_size_t(grn->statsidxs, grn->nstatsidxs, iw) >= 0);
        if(needfstats){
            char *suffix = NULL;
            GRT_SAFE_ASPRINTF(&suffix, "_%04zu_%.5e", iw, grn->freqs[iw]);
            grt_KPROC_init_fstats(grn->nr, grn->rs, grn->statsstr, suffix, local_Kproc);
            GRT_SAFE_FREE_PTR(suffix);
        }

        K_INTEG *Kint = grt_wavenumber_integral(local_mstat, grn->nr, grn->rs, local_Kproc, grn->calc_upar, grt_stable_kernel);

        // 记录到格林函数结构体内
        // 如果计算核函数过程中存在除零错误，则放弃该频率【通常在大震中距的低频段】
        recordin_GRN(iw, grn->nr, coef, Kint->sumJ, grn->u);
        if(grn->calc_upar){
            recordin_GRN(iw, grn->nr, coef, Kint->sumJz, grn->uiz);
            recordin_GRN(iw, grn->nr, coef, Kint->sumJr, grn->uir);
        }
        // ===================================================================================

        freq_invstats[iw] = local_mstat->stats;

        if(needfstats)  grt_KPROC_destroy_fstats(grn->nr, local_Kproc);

        grt_free_mod1d_state(local_mstat);

        // 记录进度条变量 
        #pragma omp critical(grn_console)
        {
            progress++;
            // 输出按网格确定的上限，nk 表示全程使用 DWM 时的采样点数
            if(print_log){
                printf("\r\033[K");
                if(dk != local_Kproc->dk){
                    GRTRaiseInfo("iw=%zu, freq=%.3e: adjust dk from %.3e to %.3e", iw, w/PI2, dk, local_Kproc->dk);
                    nk = ceil(local_Kproc->kmax / local_Kproc->dk) + 1;
                }
                GRTRaiseInfo("iw=%zu, freq=%.3e, kmax=%.3e, (DWM)nk=%zu, kref=%.3e, ncount=%zu",
                    iw, w/PI2, Kint->kmax, nk, kmax_ref, ncount);
                if(kmax_reaches_ref){
                    GRTRaiseWarning("iw=%zu, freq=%.3e: kmax reaches kmax_ref, apply %s.",
                        iw, w/PI2, GRT_EXPLAIN_CVGMETHOD(local_Kproc->cvgmet));
                }
                grt_printprogressBar("Computing Green Functions: ", progress*100/nf_valid);
            }
        } 
        
        // Free allocated memory for temporary variables
        grt_free_K_INTEG(Kint);

    } // END omega loop

    // 打印 freq_invstats
    for(size_t iw = grn->nf1; iw <= grn->nf2; ++iw){
        if(print_log && freq_invstats[iw]==GRT_INVERSE_FAILURE){
            GRTRaiseWarning("iw=%zu, freq=%e(Hz), meet Zero Divison Error, results are filled with 0.\n", iw, grn->freqs[iw]);
        }
    }
    GRT_SAFE_FREE_PTR(freq_invstats);

    // 程序运行结束时间
    struct timeval end_t;
    gettimeofday(&end_t, NULL);
    if(print_log) printf("Runtime: %.3f s\n", (end_t.tv_sec - begin_t.tv_sec) + (end_t.tv_usec - begin_t.tv_usec) / 1e6);
    fflush(stdout);

}


