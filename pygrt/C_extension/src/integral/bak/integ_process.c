/**
 * @file   integ_process.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-12
 * 
 * 使用结构体来管理与波数积分相关的参数和方法
 * 
 */

#include "grt/common/model.h"
#include "grt/integral/bak/fim.h"
#include "grt/integral/bak/safim.h"
#include "grt/integral/bak/dwm.h"
#include "grt/integral/bak/ptam_integ.h"
#include "grt/integral/bak/converg/converg.h"
#include "grt/integral/bak/converg/kmax.h"
#include "grt/integral/bak/integ_process.h"

#define GRT_MIN_NK  500  ///< 波数积分的最少采样点数，采样不足时收紧 dk

void grt_KPROC_init(
    K_INTEG_PROCESS *Kproc, real_t rmin, real_t rmax, real_t Length, real_t filonLength, real_t safilonTol, real_t filonCut,
    bool use_kmax_ref, GRT_CONVERG_MASK converg_mask)
{
    // Filon 渐近式含 1/r 和 1/sqrt(r)，不能用于零震中距
    if((filonLength > 0.0 || safilonTol > 0.0) && GRT_IS_ZERO(rmin)){
        GRTRaiseError("FIM/SAFIM cannot be used with zero epicentral distance.");
    }

    *Kproc = (K_INTEG_PROCESS){0};
    Kproc->use_kmax_ref = use_kmax_ref;
    Kproc->converg.requested_mask = converg_mask;

    // 全部震中距为零时先用阈值防止除零，随后由 prepare_grid 收紧步长
    Kproc->dk = PI2 / (Length * GRT_MAX(rmax, GRT_ZERO_DISTANCE));
    if(GRT_IS_ZERO(rmax)){
        Kproc->converg.requested_mask &= ~GRT_CONVERG_MASK_NONZERO_ONLY;
    }

    if(filonLength > 0.0){
        Kproc->applyFIM = true;
        Kproc->filondk = PI2 / (filonLength * rmax);
    } else if(safilonTol > 0.0){
        Kproc->applySAFIM = true;
        Kproc->sa_tol = safilonTol;
    }
    if(Kproc->applyFIM || Kproc->applySAFIM){
        Kproc->kcut = filonCut / rmax;
    }
}

/** 确定主积分的采样网格，使截止点系数和积分使用同一个末点 */
static void prepare_grid(K_INTEG_PROCESS *Kproc, real_t kmax)
{
    // 自动搜索时保证最小采样数，手动指定上限时避免步长跨过整个积分区间
    real_t dk = Kproc->dk;
    size_t n = ceil(kmax / dk);
    if(kmax > 0.0 && (dk >= kmax || (!Kproc->use_kmax_ref && n + 1 < GRT_MIN_NK))){
        n = GRT_MIN_NK;
        dk = kmax / n;
        Kproc->dk = dk;
    }

    // 分界点之后不足一个 DWM 步长时，全程使用 DWM
    Kproc->kmax = n * dk;
    if(!Kproc->applyFIM && !Kproc->applySAFIM){
        return;
    }
    real_t kcut = GRT_MIN(kmax, GRT_MAX(dk, Kproc->kcut));
    kcut = ceil(kcut / dk) * dk;
    if(kmax - kcut < dk){
        Kproc->kcut = Kproc->kmax;
        return;
    }

    // FIM 从 DWM 末点起按自己的步长取整，SaFIM 直接使用目标上限
    Kproc->kcut = kcut;
    real_t filondk = Kproc->filondk;
    Kproc->kmax = Kproc->applyFIM ? kcut + ceil((kmax - kcut) / filondk) * filondk : kmax;
}

size_t grt_KPROC_prepare(K_INTEG_PROCESS *Kproc, MODEL1D_STATE *mstat, GRT_KernelFunc kerfunc, bool calc_upar, real_t kmax_low, real_t kmax_ref)
{
    GRT_CONVERG_METHODS *converg = &Kproc->converg;
    grt_converg_select(converg, mstat);

    size_t ncount = 0;
    real_t kmax = kmax_ref;
    if(!Kproc->use_kmax_ref){
        kmax = grt_predict_kmax(mstat, kerfunc, converg, calc_upar, Kproc->dk, kmax_low, kmax_ref, &ncount);
    }
    Kproc->reached_kmax_ref = kmax >= kmax_ref;
    prepare_grid(Kproc, kmax);
    grt_converg_init(converg, mstat, kerfunc, calc_upar, Kproc->kmax, Kproc->reached_kmax_ref);

    return ncount;
}

void grt_KPROC_warn_kmax_ref(const K_INTEG_PROCESS *Kproc, const MODEL1D *mod1d, size_t iw, const real_t *freqs)
{
    if(Kproc->use_kmax_ref || !Kproc->reached_kmax_ref){
        return;
    }

    const GRT_CONVERG_METHODS *converg = &Kproc->converg;
    const char *action = "";
    if(GRT_CONVERGE_HAS_DCM(converg->enabled_mask)){
        // 同深时搜索前已启用 DCM，动态解在最后一个试算点仍可能通过尾项检验
        if(GRT_SAME_DEPTH(mod1d->depsrc, mod1d->deprcv)){
            if(converg->dcm.has_tail){
                return;
            }
        } else {
            action = " Continuing with DCM.";
        }
    } else if(GRT_CONVERGE_HAS_PTAM(converg->enabled_mask)){
        action = " Continuing with PTAM.";
    }
    const char *message = "k-search reached kmax_ref.";
    if(freqs != NULL){
        GRTRaiseWarning("iw=%zu, freq=%.3e: %s%s", iw, freqs[iw], message, action);
    } else {
        GRTRaiseWarning("%s%s", message, action);
    }
}


void grt_KPROC_init_fstats(
    const size_t nr, const real_t *rs,
    const char *statsstr, const char *suffix, K_INTEG_PROCESS *Kproc)
{
    if(statsstr == NULL){
        return;
    }

    if(Kproc->fstats[0] != NULL || Kproc->fstats[1] != NULL){
        GRTRaiseError("Kernel statistics files are already open.");
    }

    // 为当前频率创建波数积分记录文件
    char *fname = NULL;
    GRT_SAFE_ASPRINTF(&fname, "%s/K%s", statsstr, suffix);
    Kproc->fstats[0] = GRTCheckOpenFile(fname, "wb");

    // 改造后的核函数保存在同一目录，文件名前加 m
    if(GRT_CONVERGE_HAS_ANY(Kproc->converg.enabled_mask, GRT_CONVERG_MASK_MODIFY_KERNEL)){
        GRT_SAFE_ASPRINTF(&fname, "%s/mK%s", statsstr, suffix);
        Kproc->fstats[1] = GRTCheckOpenFile(fname, "wb");
    }

    // PTAM 按震中距分别保存实际使用的核函数和积分峰谷值
    if(GRT_CONVERGE_HAS_PTAM(Kproc->converg.enabled_mask)){
        char *ptam_dirname = NULL;
        GRT_CONVERG_PTAM_STATS *ptam = GRT_SAFE_CALLOC(nr, sizeof(*ptam));
        Kproc->converg.ptam = ptam;
        for(size_t ir = 0; ir < nr; ++ir){
            if(GRT_IS_ZERO(rs[ir])){
                continue;
            }
            GRT_SAFE_ASPRINTF(&ptam_dirname, "%s/PTAM_%04zu_%.5e", statsstr, ir, rs[ir]);
            GRTCheckMakeDir(ptam_dirname);

            GRT_SAFE_ASPRINTF(&fname, "%s/K%s", ptam_dirname, suffix);
            ptam[ir].kernel = GRTCheckOpenFile(fname, "wb");
            GRT_SAFE_ASPRINTF(&fname, "%s/PTAM%s", ptam_dirname, suffix);
            ptam[ir].extrema = GRTCheckOpenFile(fname, "wb");
        }
        GRT_SAFE_FREE_PTR(ptam_dirname);
    }
    GRT_SAFE_FREE_PTR(fname);
}

void grt_KPROC_destroy_fstats(const size_t nr, K_INTEG_PROCESS *Kproc)
{
    for(int i = 0; i < 2; ++i){
        if(Kproc->fstats[i] != NULL){
            fclose(Kproc->fstats[i]);
            Kproc->fstats[i] = NULL;
        }
    }

    GRT_CONVERG_PTAM_STATS *ptam = Kproc->converg.ptam;
    if(ptam != NULL){
        for(size_t ir = 0; ir < nr; ++ir){
            if(ptam[ir].kernel == NULL){
                continue;
            }
            fclose(ptam[ir].kernel);
            fclose(ptam[ir].extrema);
        }
        GRT_SAFE_FREE_PTR(Kproc->converg.ptam);
    }
}


K_INTEG * grt_wavenumber_integral(
    MODEL1D_STATE *mstat, size_t nr, const real_t *rs, K_INTEG_PROCESS *Kproc, bool calc_upar, GRT_KernelFunc kerfunc)
{
    K_INTEG *Kint = grt_init_K_INTEG(calc_upar, nr);
    if(Kproc->kmax <= 0.0){
        return Kint;
    }

    const GRT_CONVERG_METHODS *converg = &Kproc->converg;
    const real_t dk = Kproc->dk;
    const real_t kmax = Kproc->kmax;

    // 主积分先用 DWM，未指定 Filon 时直接积分到 kmax
    real_t kcut = (Kproc->applyFIM || Kproc->applySAFIM) ? Kproc->kcut : kmax;
    // 切换到 Filon 时修正 DWM 右端点，只有 PTAM 直接续接时才将交接点视为内点
    bool use_ptam = GRT_CONVERGE_HAS_PTAM(converg->enabled_mask);
    bool correct_right = (kcut < kmax) || !use_ptam;
    real_t k = grt_discrete_integ(mstat, dk, kcut, correct_right, nr, rs, converg, Kint, Kproc->fstats, kerfunc);

    if(Kproc->applyFIM && kcut < kmax){
        k = grt_linear_filon_integ(mstat, k, dk, Kproc->filondk, kmax, nr, rs, converg, Kint, Kproc->fstats, kerfunc);
    } else if(Kproc->applySAFIM && kcut < kmax){
        k = grt_sa_filon_integ(mstat, k, dk, Kproc->sa_tol, kmax, nr, rs, converg, Kint, Kproc->fstats, kerfunc);
    }

    // 从主积分的实际末点对余核续积分，再补回解析项
    if(use_ptam){
        grt_ptam_integrate(mstat, k, dk, nr, rs, converg, Kint, kerfunc);
    }
    grt_converg_correction(nr, rs, dk, converg, Kint);
    return Kint;
}
