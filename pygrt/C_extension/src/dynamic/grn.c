/**
 * @file   grn.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 *
 * 通过自适应波数积分和 DCM 尾项校正计算动态格林函数频谱
 */

#include <string.h>
#include <sys/time.h>

#include "grt/common/progressbar.h"
#include "grt/common/search.h"
#include "grt/dynamic/grn.h"
#include "grt/integral/integral.h"


/**
 * 将各震中距的积分结果写入当前频点的格林函数谱
 *
 * @param[in]   iw    频率下标
 * @param[in]   nr    震中距个数
 * @param[in]   coef  公共比例因子
 * @param[in]   sumJ  积分结果
 * @param[out]  grn   三分量频谱
 */
static void store_spectrum(size_t iw, size_t nr, cplx_t coef, const cplxIntegGrid sumJ[nr], pcplxChnlGrid grn[nr])
{
    cplxChnlGrid u = {0};
    for(size_t ir = 0; ir < nr; ++ir){
        grt_merge_Pk(sumJ[ir], u);
        GRT_LOOP_ChnlGrid(im, c){
            if(GRT_SRC_M_ORDERS[im] == 0 && GRT_ZRT_CODES[c] == 'T'){
                continue;
            }
            grn[ir][im][c][iw] = coef * u[im][c];
        }
    }
}

void grt_integ_grn_spec(MODEL1D *mod1d, GRNSPEC *grn, real_t k0, real_t ampk, real_t vmin, real_t tol, bool print_log)
{
    if(print_log){
        GRTRaiseInfo("depsrc = %.3e, deprcv = %.3e", mod1d->depsrc, mod1d->deprcv);
    }

    // 刚性边界上只求位移时，直接返回零频谱，跳过频率循环和波数积分
    if(!grn->calc_upar && grt_is_rigid_receiver(mod1d)){
        if(print_log){
            GRTRaiseInfo("Rigid receiver, skipping integration at all frequencies, neval=0");
        }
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

    const real_t rho = mod1d->Rho[mod1d->isrc]; // 震源区密度
    const real_t fac = 1.0/(4.0*PI*rho);

    // 进度条变量
    int progress = 0;

    mod1d->omgref = PI2*grn->freqs[grn->nf2];
    // 只算零频格点时用复频率的模作参考，避免对数衰减律除以零
    if(mod1d->omgref == 0.0){
        mod1d->omgref = grn->wI;
    }

    real_t hs = GRT_MAX(mod1d->depgap, GRT_MIN_DEPTH_GAP_SRC_RCV);
    real_t kbase = k0 * PI / hs;

    // 实际计算的频点数
    size_t nf_band = grn->nf2 - grn->nf1 + 1;

    // 各频率独立积分，按计算量动态调度
    #pragma omp parallel for schedule(guided) default(shared)
    for(size_t iw = grn->nf1; iw <= grn->nf2; ++iw){
        real_t w = grn->freqs[iw]*PI2;     // 实频率
        cplx_t omega = w - grn->wI*I; // 复数频率 omega = w - i*wI

        MODEL1D_STATE *mstat = grt_init_mod1d_state(mod1d);

        // 将 omega 计入模型结构体
        grt_update_mod1d_state_omega(mstat, omega, false);

        real_t kmax = hypot(kbase, ampk * w / vmin);
        cplx_t coef = -fac / GRT_SQUARE(omega);
        char *suffix = NULL;
        if(grn->statsstr != NULL && grt_findElement_size_t(grn->statsidxs, grn->nstatsidxs, iw) >= 0){
            GRT_SAFE_ASPRINTF(&suffix, "_%04zu_%.5e", iw, grn->freqs[iw]);
        }
        K_INTEG *Kint = grt_adaptive_integ(mstat, grn->nr, grn->rs, kmax, tol, grn->calc_upar,
                                          suffix ? grn->statsstr : NULL, suffix);
        GRT_SAFE_FREE_PTR(suffix);

        // 记录到格林函数结构体内
        store_spectrum(iw, grn->nr, coef, Kint->sumJ, grn->u);
        if(grn->calc_upar){
            store_spectrum(iw, grn->nr, coef, Kint->sumJz, grn->uiz);
            store_spectrum(iw, grn->nr, coef, Kint->sumJr, grn->uir);
        }
        // 更新进度条
        #pragma omp critical(grn_console)
        {
            progress++;
            if(print_log){
                printf("\r\033[K");
                GRTRaiseInfo("iw=%zu, freq=%.3e, kmax=%.3e, neval=%zu", iw, grn->freqs[iw], kmax, mstat->neval);
                grt_printprogressBar("Computing Green Functions: ", progress*100/nf_band);
            }
        }

        // 释放积分结果和模型状态
        grt_free_K_INTEG(Kint);
        grt_free_mod1d_state(mstat);
    }

    // 程序运行结束时间
    struct timeval end_t;
    gettimeofday(&end_t, NULL);
    if(print_log){
        printf("Runtime: %.3f s\n", (end_t.tv_sec - begin_t.tv_sec) + (end_t.tv_usec - begin_t.tv_usec) / 1e6);
    }
    fflush(stdout);
}
