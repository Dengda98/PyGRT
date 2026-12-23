/**
 * @file   converg.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-16
 *
 * 波数积分收敛方法的选择、初始化、核函数改造和积分后处理
 */

#include <string.h>

#include "grt/integral/bak/converg/converg.h"
#include "grt/integral/bak/dcm0.h"
#include "grt/integral/bak/converg/sam.h"
#include "grt/integral/k_integ.h"

GRT_CONVERG_MASK grt_converg_parse(const char *arg)
{
    GRT_CONVERG_MASK mask = GRT_CONVERG_METHOD_NONE;
    if(strcmp(arg, "n") == 0){
        return mask;
    }

    const char *token = arg;
    while(true){
        size_t len = strcspn(token, ",");
        GRT_CONVERG_METHOD_TYPE method;
        if(len == 2 && strncmp(token, "s1", len) == 0){
            method = GRT_CONVERG_METHOD_SAM_1;
        } else if(len == 1 && *token == 'd'){
            method = GRT_CONVERG_METHOD_DCM;
        } else if(len == 1 && *token == 'p'){
            method = GRT_CONVERG_METHOD_PTAM;
        } else {
            GRTBadOptionError(C, "Expected s1, d, p or n alone, got '%s'.", arg);
        }
        mask |= method;
        if(token[len] == '\0'){
            break;
        }
        token += len + 1;
    }
    if(GRT_CONVERGE_HAS_DCM(mask) && GRT_CONVERGE_HAS_PTAM(mask)){
        GRTBadOptionError(C, "DCM and PTAM are mutually exclusive.");
    }
    return mask;
}

void grt_converg_select(GRT_CONVERG_METHODS *converg, const MODEL1D_STATE *mstat)
{
    const MODEL1D *mod = mstat->mod1d;
    const GRT_CONVERG_MASK requested = converg->requested_mask;

    // 清除上一频点的选择和尾项
    converg->enabled_mask = GRT_CONVERG_METHOD_NONE;
    converg->dcm.kmax = 0.0;
    converg->dcm.has_tail = false;

    // SAM 只取决于用户选择和源台间是否存在适用的局部路径
    if(GRT_CONVERGE_HAS_SAM_1(requested)){
        grt_sam_prepare(mstat, &converg->sam);
        if(converg->sam.npath > 0){
            converg->enabled_mask |= GRT_CONVERG_METHOD_SAM_1;
        }
    }

    // 同深 DCM 需要在搜索上限时估计尾项
    if(GRT_CONVERGE_HAS_DCM(requested) && GRT_SAME_DEPTH(mod->depsrc, mod->deprcv)){
        converg->enabled_mask |= GRT_CONVERG_METHOD_DCM;
    }
}

void grt_converg_init(
    GRT_CONVERG_METHODS *converg, MODEL1D_STATE *mstat, GRT_KernelFunc kerfunc, bool calc_upar, real_t kmax, bool reached_kmax_ref)
{
    // 达到参考上限时，在已有方法上叠加所选的 DCM 或 PTAM
    if(reached_kmax_ref){
        converg->enabled_mask |= converg->requested_mask & GRT_CONVERG_MASK_TRIGGER_AT_KMAX_REF;
    }

    // 搜索已经保存的截止点无需再次计算
    GRT_CONVERG_DCM_COEF *dcm = &converg->dcm;
    if(!GRT_CONVERGE_HAS_DCM(converg->enabled_mask) || kmax <= 0.0 || dcm->kmax == kmax){
        return;
    }

    // 保留搜索拟合的 B，将 B/K^2 换算到实际末点
    if(dcm->has_tail){
        real_t scale = GRT_SQUARE(dcm->kmax / kmax);
        GRT_LOOP_ChnlGrid(im, c){
            dcm->QWV_tail[im][c] *= scale;
            if(calc_upar){
                dcm->QWVz_tail[im][c] *= scale;
            }
        }
    }
    dcm->kmax = kmax;
    kerfunc(mstat, kmax, dcm->QWV_cut, calc_upar, dcm->QWVz_cut);
    grt_converg_modify_kernel(converg, GRT_CONVERG_MASK_MODIFY_KMAX_KERNEL, kmax, dcm->QWV_cut, calc_upar, dcm->QWVz_cut);
}

void grt_dcm_subtract_k0(
    const GRT_CONVERG_DCM_COEF *dcm, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_upar, cplxChnlGrid QWVz1)
{
    // 仅矩源位移和单力源深度导数的扣除项含 k 的一次项
    GRT_LOOP_ChnlGrid(im, c){
        if(GRT_SRC_M_INDEX_IS_FORCE(im)){
            QWV0[im][c] -= dcm->QWV_cut[im][c];
            if(calc_upar){
                QWVz1[im][c] -= dcm->QWVz_cut[im][c] / dcm->kmax;
            }
        } else {
            QWV1[im][c] -= dcm->QWV_cut[im][c];
        }
    }
}

void grt_converg_modify_k0(
    const GRT_CONVERG_METHODS *converg, GRT_CONVERG_MASK methods, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_upar, cplxChnlGrid QWVz1)
{
    if(converg == NULL){
        return;
    }
    methods &= converg->enabled_mask;
    if(GRT_CONVERGE_HAS_SAM_1(methods)){
        grt_sam_subtract_k0(&converg->sam, QWV0, QWV1, calc_upar, QWVz1);
    }
    if(GRT_CONVERGE_HAS_DCM(methods)){
        grt_dcm_subtract_k0(&converg->dcm, QWV0, QWV1, calc_upar, QWVz1);
    }
}


void grt_converg_correction(size_t nr, const real_t *rs, real_t dk, const GRT_CONVERG_METHODS *converg, K_INTEG *Kint)
{
    const GRT_CONVERG_MASK enabled_mask = converg->enabled_mask;

    // 先校正余核，再补回 SAM 的解析积分
    if(GRT_CONVERGE_HAS_DCM(enabled_mask)){
        grt_dcm_correction(nr, rs, dk, &converg->dcm, Kint);
    }
    if(GRT_CONVERGE_HAS_SAM_1(enabled_mask)){
        grt_sam_correction(nr, rs, dk, &converg->sam, Kint);
    }
}

K_INTEG *grt_converg_static_halfspace(GRT_CONVERG_METHODS *converg, const MODEL1D_STATE *mstat, size_t nr, const real_t *rs, bool calc_upar)
{
    const MODEL1D *mod = mstat->mod1d;
    if(!GRT_CONVERGE_HAS_SAM_1(converg->requested_mask) || mod->nmodarr != 1 || mod->botbound != GRT_BOUND_HALFSPACE){
        return NULL;
    }

    // 单层静态解仅含直达波和至多一次上边界反射
    converg->enabled_mask = GRT_CONVERG_METHOD_SAM_1;
    grt_sam_prepare(mstat, &converg->sam);
    K_INTEG *Kint = grt_init_K_INTEG(calc_upar, nr);
    grt_sam_correction(nr, rs, 1.0, &converg->sam, Kint);
    return Kint;
}
