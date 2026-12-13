/**
 * @file   integ_process.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 * 
 * 使用结构体来管理与波数积分相关的参数和方法
 * 
 */

#include "grt/common/model.h"
#include "grt/integral/ptam.h"
#include "grt/integral/fim.h"
#include "grt/integral/safim.h"
#include "grt/integral/dwm.h"
#include "grt/integral/dcm.h"
#include "grt/integral/integ_process.h"



void grt_KPROC_init_fstats(
    const size_t nr, const real_t *rs, 
    const char *statsstr, const char *suffix, K_INTEG_PROCESS *Kproc)
{
    if(statsstr == NULL)  return;

    if(Kproc->fstats[0] != NULL || Kproc->fstats[1] != NULL){
        GRTRaiseError("Kernel statistics files are already open.");
    }

    // 为当前频率创建波数积分记录文件
    char *fname = NULL;
    GRT_SAFE_ASPRINTF(&fname, "%s/K%s", statsstr, suffix);
    Kproc->fstats[0] = GRTCheckOpenFile(fname, "wb");

    // 改造后的核函数保存在同一目录，文件名前加 m
    bool modifies_kernel = (Kproc->cvgmet == K_INTEG_CONVERG_DCM);
    if(modifies_kernel){
        GRT_SAFE_ASPRINTF(&fname, "%s/mK%s", statsstr, suffix);
        Kproc->fstats[1] = GRTCheckOpenFile(fname, "wb");
    }

    // PTAM 按震中距分别保存实际使用的核函数和积分峰谷值
    char *ptam_dirname = NULL;
    if(Kproc->cvgmet == K_INTEG_CONVERG_PTAM){
        Kproc->ptam_fstatsnr = GRT_SAFE_CALLOC(nr, sizeof(*Kproc->ptam_fstatsnr));
        for(size_t ir = 0; ir < nr; ++ir){
            // 新建文件夹目录 
            GRT_SAFE_ASPRINTF(&ptam_dirname, "%s/PTAM_%04zu_%.5e", statsstr, ir, rs[ir]);
            GRTCheckMakeDir(ptam_dirname);

            GRT_SAFE_ASPRINTF(&fname, "%s/K%s", ptam_dirname, suffix);
            Kproc->ptam_fstatsnr[ir][0] = GRTCheckOpenFile(fname, "wb");
            GRT_SAFE_ASPRINTF(&fname, "%s/PTAM%s", ptam_dirname, suffix);
            Kproc->ptam_fstatsnr[ir][1] = GRTCheckOpenFile(fname, "wb");
        }
    }
    
    GRT_SAFE_FREE_PTR(fname);
    GRT_SAFE_FREE_PTR(ptam_dirname);
}


/**
 * 关闭一组积分记录文件
 *
 * @param[in,out]  fstats  文件指针数组
 */
static void close_fstats(FILE *fstats[2])
{
    for(int i = 0; i < 2; ++i){
        if(fstats[i] != NULL){
            fclose(fstats[i]);
            fstats[i] = NULL;
        }
    }
}

void grt_KPROC_destroy_fstats(const size_t nr, K_INTEG_PROCESS *Kproc)
{
    close_fstats(Kproc->fstats);
    if(Kproc->ptam_fstatsnr != NULL){
        for(size_t ir = 0; ir < nr; ++ir){
            close_fstats(Kproc->ptam_fstatsnr[ir]);
        }
        GRT_SAFE_FREE_PTR(Kproc->ptam_fstatsnr);
    }
}




K_INTEG * grt_wavenumber_integral(
    MODEL1D_STATE *mstat, size_t nr, real_t *rs, K_INTEG_PROCESS *Kproc, bool calc_upar, GRT_KernelFunc kerfunc)
{
    K_INTEG *Kint = grt_init_K_INTEG(calc_upar, nr);
    Kint->applyDCM = Kproc->cvgmet == K_INTEG_CONVERG_DCM;
    if(Kproc->kmax <= 0.0){
        return Kint;
    }

    // DCM 的扣除和补回共用目标上限，不随积分网格取整
    Kint->kmax = Kproc->kmax;
    if(Kint->applyDCM){
        kerfunc(mstat, Kint->kmax, Kint->QWV_kmax, Kint->calc_upar, Kint->QWVz_kmax);
        if(mstat->stats == GRT_INVERSE_FAILURE){
            return Kint;
        }
    }

    // 零波数端点由 DWM 处理，指定 +o0 时也至少走一步
    bool isFilon = Kproc->applyFIM || Kproc->applySAFIM;
    real_t kcut = Kproc->kmax;
    if(isFilon){
        kcut = GRT_MIN(Kproc->kmax, GRT_MAX(Kproc->dk, Kproc->kcut));
    }
    real_t k = grt_discrete_integ(
        mstat, Kproc->dk, kcut, isFilon ? 0.0 : Kproc->keps, nr, rs,
        Kint, Kproc->fstats, kerfunc);
    if(mstat->stats == GRT_INVERSE_FAILURE){
        return Kint;
    }

    // DWM 结束后，剩余区间至少有一个 dk 才继续做 Filon 积分
    bool has_interval = (Kproc->kmax - k) >= Kproc->dk;
    if(has_interval && Kproc->applyFIM){
        k = grt_linear_filon_integ(
            mstat, k, Kproc->dk, Kproc->filondk, Kproc->kmax, Kproc->keps, nr, rs,
            Kint, Kproc->fstats, kerfunc);
    }
    else if(has_interval && Kproc->applySAFIM){
        // 用复频率的模确定分界，避免动态零频点的 kref 为 0
        real_t kref = cabs(mstat->omega) / Kproc->vmin * Kproc->ampk;
        k = grt_sa_filon_integ(
            mstat, k, Kproc->dk, Kproc->sa_tol, Kproc->kmax, kref, nr, rs,
            Kint, Kproc->fstats, kerfunc);
    }

    if(mstat->stats == GRT_INVERSE_FAILURE){
        return Kint;
    }

    // 显式收敛
    if(Kproc->cvgmet == K_INTEG_CONVERG_PTAM){
        grt_PTA_method(
            mstat, k, Kproc->dk, nr, rs, 
            Kint, Kproc->ptam_fstatsnr, kerfunc);
    }
    else if(Kint->applyDCM){
        grt_dcm_correction(nr, rs, Kproc->dk, Kint->kmax, Kint, true);
    }

    return Kint;
}
