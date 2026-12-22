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
#include "grt/integral/bak/integ_process.h"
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

    mod1d->omgref = PI2*grn->freqs[grn->nf2];
    // 只算零频格点时用复频率的模作参考，避免对数衰减律除以零
    if(mod1d->omgref == 0.0){
        mod1d->omgref = grn->wI;
    }

    if(print_log){
        GRTRaiseInfo("depsrc = %.3e, deprcv = %.3e", mod1d->depsrc, mod1d->deprcv);
    }

    // 实际计算的频点数
    size_t nf_band = grn->nf2 - grn->nf1 + 1;

    // 频率omega循环
    // schedule语句可以动态调度任务，最大程度地使用计算资源
    #pragma omp parallel for schedule(guided) default(shared) 
    for(size_t iw = grn->nf1; iw <= grn->nf2; ++iw){
        real_t w = grn->freqs[iw]*PI2;     // 实频率
        cplx_t omega = w - grn->wI*I; // 复数频率 omega = w - i*wI

        // 每个频点独立保存积分状态和统计文件
        K_INTEG_PROCESS __KPROC = *Kproc;  // 只需浅拷贝
        K_INTEG_PROCESS *local_Kproc = &__KPROC;

        MODEL1D_STATE *local_mstat = grt_init_mod1d_state(mod1d);

        // 将 omega 计入模型结构体
        grt_update_mod1d_state_omega(local_mstat, omega, false);

        // 每个频点独立确定积分上限和收敛方法
        real_t kmax_ref = hypot(local_Kproc->k0, local_Kproc->ampk * w / local_Kproc->vmin);
        size_t ncount = grt_KPROC_prepare(local_Kproc, local_mstat, grt_stable_kernel, grn->calc_upar, w / local_Kproc->vmin, kmax_ref);

        // coef 必须用最终 dk（可能因 nk 下限被收紧）
        cplx_t coef = - local_Kproc->dk * fac / GRT_SQUARE(omega);

        // 确定实际使用的收敛方法后再创建当前频率的积分记录文件
        bool needfstats = (grn->statsstr != NULL && grt_findElement_size_t(grn->statsidxs, grn->nstatsidxs, iw) >= 0);
        if(needfstats){
            char *suffix = NULL;
            GRT_SAFE_ASPRINTF(&suffix, "_%04zu_%.5e", iw, grn->freqs[iw]);
            grt_KPROC_init_fstats(grn->nr, grn->rs, grn->statsstr, suffix, local_Kproc);
            GRT_SAFE_FREE_PTR(suffix);
        }

        K_INTEG *Kint = grt_wavenumber_integral(local_mstat, grn->nr, grn->rs, local_Kproc, grn->calc_upar, grt_stable_kernel);

        // 记录到格林函数结构体内
        recordin_GRN(iw, grn->nr, coef, Kint->sumJ, grn->u);
        if(grn->calc_upar){
            recordin_GRN(iw, grn->nr, coef, Kint->sumJz, grn->uiz);
            recordin_GRN(iw, grn->nr, coef, Kint->sumJr, grn->uir);
        }
        // ===================================================================================

        if(needfstats)  grt_KPROC_destroy_fstats(grn->nr, local_Kproc);

        grt_free_mod1d_state(local_mstat);

        // 记录进度条变量 
        #pragma omp critical(grn_console)
        {
            progress++;
            if(print_log){
                printf("\r\033[K");
                GRTRaiseInfo("iw=%zu, freq=%.3e, kmax=%.3e, ncount=%zu", iw, grn->freqs[iw], local_Kproc->kmax, ncount);
                grt_KPROC_warn_kmax_ref(local_Kproc, mod1d, iw, grn->freqs);
                grt_printprogressBar("Computing Green Functions: ", progress*100/nf_band);
            }
        } 
        
        // Free allocated memory for temporary variables
        grt_free_K_INTEG(Kint);

    } // END omega loop

    // 程序运行结束时间
    struct timeval end_t;
    gettimeofday(&end_t, NULL);
    if(print_log) printf("Runtime: %.3f s\n", (end_t.tv_sec - begin_t.tv_sec) + (end_t.tv_usec - begin_t.tv_usec) / 1e6);
    fflush(stdout);

}


