/**
 * @file   secular.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-07
 * 
 *     计算Rayleigh波和Love波的久期函数
 * 
 */

#include <stdio.h>
#include <complex.h>
#include <string.h>
#include <stdlib.h>

#include "grt/dynamic/layer.h"

#include "grt/common/RT_matrix.h"
#include "grt/common/model.h"
#include "grt/common/matrix.h"
#include "grt/common/search.h"

#include "grt/modal/secular.h"


/*
 * 第 i 层顶面向上看有 d_i^+ = F_i u_i^+，底面向下看有 u_{i+1}^- = G_i d_{i+1}^-
 * 先将反射矩阵移到层的另一端，再与未附加时延的局部 RT 系数合并
 *
 * 自上而下，j = i+1，P = D_i F_i U_i
 *   X_j = (I - RD_j P)^(-1) TU_j,    F_j = RU_j + TD_j P X_j
 * 自下而上，j = i+1，Q = U_j G_j D_j
 *   Y_j = (I - RU_j Q)^(-1) TD_j,    G_i = RD_j + TU_j Q Y_j
 *
 * 回代时第 i 层只需保存 F_i 和 X_{i+1}，或 G_i 和 Y_{i+1}
 * 层内的 TU, TD 只含时延 U_i, D_i，invT 为上述 X 或 Y
 */

/**
 * 从两端递推到 Rayleigh 波参考面，固液参考面由三阶匹配单独处理
 * @param[in,out]  mstat          已更新波数的模型状态
 * @param[in]      iref           参考层
 * @param[in]      match_top      是否直接匹配顶面边界条件
 * @param[in]      path           参考面类型和可选的回代数组
 */
static void grt_GRT_matrix_Rayl(MODEL1D_STATE *mstat, size_t iref, bool match_top, const MODAL_PATH *path)
{
    const MODEL1D *model = mstat->mod1d;
    RT_MATRIX *upper = &mstat->M_FA;
    RT_MATRIX *lower = &mstat->M_BL;
    grt_reset_RT_matrix_PSV(upper);
    grt_reset_RT_matrix_PSV(lower);

    // 顶面直接匹配时不构造可能有极点的自由面反射矩阵
    if(!match_top){
        grt_topbound_RU_PSV(mstat);
        grt_cmat2x2_assign(mstat->M_top.RU, upper->RU);
    }
    for(size_t i = 0; i < iref; ++i){
        RT_MATRIX *layer = path->layers ? &path->layers[i] : NULL;
        cplx_t U[2][2], D[2][2];
        grt_get_layer_delay_PSV(mstat, i, model->Thk[i], U, D);
        if(layer){
            grt_cmat2x2_assign(upper->RU, layer->RU);
            grt_cmat2x2_assign(U, layer->TU);
            grt_cmat2x2_assign(D, layer->TD);
        }

        bool halfspace = i == 0 && model->topbound == GRT_BOUND_HALFSPACE;
        if(!halfspace){
            grt_cmat2x2_mul(D, upper->RU, upper->RU);
            grt_cmat2x2_mul(upper->RU, U, upper->RU);
        }
        if(i + 1 == iref && path->mixed){
            break;
        }
        RT_MATRIX local = {0};
        grt_RT_matrix_PSV(mstat, i + 1, &local);
        if(halfspace){
            // 上半空间无返回波，X = TU
            grt_cmat2x2_assign(local.RU, upper->RU);
            grt_cmat2x2_assign(local.TU, upper->invT);
        } else {
            grt_recursion_RU_PSV(upper, &local, upper);
        }
        if(layer){
            grt_cmat2x2_assign(upper->invT, layer->invT);
        }
    }

    // 底面直接匹配时上部反射已知，底部半空间则从无上行入射波开始
    if(path->bottom_reference){
        return;
    }
    for(size_t i = model->n - 1; i-- > iref;){
        if(i + 2 == model->n){
            if(model->botbound == GRT_BOUND_HALFSPACE){
                // 下半空间无返回波，Y = TD
                grt_RT_matrix_PSV(mstat, i + 1, lower);
                grt_cmat2x2_assign(lower->TD, lower->invT);
            } else {
                grt_get_layer_reflection_PSV(mstat, i, WAVE_DOWN, model->botbound, lower->RD);
            }
        } else {
            RT_MATRIX local = {0};
            grt_RT_matrix_PSV(mstat, i + 1, &local);
            grt_recursion_RD_PSV(&local, lower, lower);
        }

        cplx_t U[2][2], D[2][2];
        grt_get_layer_delay_PSV(mstat, i, model->Thk[i], U, D);
        if(path->layers){
            RT_MATRIX *layer = &path->layers[i];
            grt_cmat2x2_assign(lower->RD, layer->RD);
            grt_cmat2x2_assign(lower->invT, layer->invT);
            grt_cmat2x2_assign(U, layer->TU);
            grt_cmat2x2_assign(D, layer->TD);
        }
        grt_cmat2x2_mul(U, lower->RD, lower->RD);
        grt_cmat2x2_mul(lower->RD, D, lower->RD);
    }
}


/**
 * 仅在参考层所在的连续固体区段内递推 Love 波，液体端面取自由边界
 * @param[in,out]  mstat          已更新波数的模型状态
 * @param[in]      iref           参考层
 * @param[in,out]  path           固体区段范围和可选的回代数组
 */
static void grt_GRT_matrix_Love(MODEL1D_STATE *mstat, size_t iref, MODAL_PATH *path)
{
    const MODEL1D *model = mstat->mod1d;
    size_t nmaterial = model->botbound == GRT_BOUND_HALFSPACE ? model->n : model->n - 1;
    if(iref >= nmaterial || model->isLiquid[iref]){
        GRTRaiseError("The Love-wave reference layer must be solid.");
    }
    size_t first = iref;
    size_t end = iref + 1;
    while(first > 0 && !model->isLiquid[first - 1]){
        --first;
    }
    while(end < nmaterial && !model->isLiquid[end]){
        ++end;
    }
    GRT_BOUND_TYPE top = first == 0 ? model->topbound : GRT_BOUND_FREE;
    GRT_BOUND_TYPE bot = end == nmaterial ? model->botbound : GRT_BOUND_FREE;
    path->first = first;
    path->end = end;

    RT_MATRIX *upper = &mstat->M_FA;
    RT_MATRIX *lower = &mstat->M_BL;
    grt_reset_RT_matrix_SH(upper);
    grt_reset_RT_matrix_SH(lower);

    // 两端自由且全段处在同一 S 波临界点时，直接恢复常位移模态
    if(path->layers && top == GRT_BOUND_FREE && bot == GRT_BOUND_FREE){
        path->constant = true;
        for(size_t i = first; i < end; ++i){
            if(fabs(creal(mstat->c_phase) - model->Vb[i]) > GRT_EIGENV_DELTA_XTOL*fmax(1.0, model->Vb[i])){
                path->constant = false;
                break;
            }
        }
        if(path->constant){
            upper->RUL = lower->RDL = 1.0;
            return;
        }
    }

    if(top != GRT_BOUND_HALFSPACE){
        upper->RUL = grt_get_layer_reflection_SH(mstat, first, top);
    }
    for(size_t i = first; i < iref; ++i){
        cplx_t E = grt_get_layer_delay_SH(mstat, i, model->Thk[i]);
        cplx_t F = upper->RUL;
        RT_MATRIX local = {0};
        grt_RT_matrix_SH(mstat, i + 1, &local);
        if(i == first && top == GRT_BOUND_HALFSPACE){
            upper->RUL = local.RUL;
            upper->invTL = local.TUL;
        } else {
            upper->RUL *= E*E;
            grt_recursion_RU_SH(upper, &local, upper);
        }
        if(path->layers){
            RT_MATRIX *layer = &path->layers[i];
            layer->RUL = F;
            layer->invTL = upper->invTL;
            layer->TUL = layer->TDL = E;
        }
    }

    size_t last = bot == GRT_BOUND_HALFSPACE ? end - 1 : end;
    for(size_t i = last; i-- > iref;){
        if(i + 1 == end){
            lower->RDL = grt_get_layer_reflection_SH(mstat, i, bot);
        } else if(i + 1 == last && bot == GRT_BOUND_HALFSPACE){
            grt_RT_matrix_SH(mstat, i + 1, lower);
            lower->invTL = lower->TDL;
        } else {
            RT_MATRIX local = {0};
            grt_RT_matrix_SH(mstat, i + 1, &local);
            grt_recursion_RD_SH(&local, lower, lower);
        }
        cplx_t E = grt_get_layer_delay_SH(mstat, i, model->Thk[i]);
        if(path->layers){
            RT_MATRIX *layer = &path->layers[i];
            layer->RDL = lower->RDL;
            layer->invTL = lower->invTL;
            layer->TUL = layer->TDL = E;
        }
        lower->RDL *= E*E;
    }
}

real_t grt_secular_function_cbegin(const MODEL1D_STATE *mstat, const size_t iref, DISPER_TYPE wtype)
{
    real_t cbegin = 0.0;
    bool *isLiquid = mstat->mod1d->isLiquid;
    real_t *Va = mstat->mod1d->Va;
    real_t *Vb = mstat->mod1d->Vb;

    bool default_boundary = mstat->mod1d->topbound == GRT_BOUND_FREE && mstat->mod1d->botbound == GRT_BOUND_HALFSPACE;
    if(!default_boundary){
        return 0.0;
    }
    if(wtype == GRT_DISPERSION_RAYL){
        // 逻辑应与 grt_secular_state_Rayl 函数相互呼应
        // 界面两侧均为固体
        if(! isLiquid[iref] && (iref==0 || (! isLiquid[iref-1]))){
            if(iref > 0)  cbegin = Vb[iref];
        }
        // 界面两侧均为液体
        else if(isLiquid[iref] && (iref==0 || (isLiquid[iref-1]))){
            cbegin = Va[iref];
        }
    }
    else if(wtype == GRT_DISPERSION_LOVE){
        cbegin = Vb[iref];
    }
    
    return cbegin;
}

/** 从模最大的行求二维匹配矩阵的零空间 */
static void null_vector(const cplx_t M[2][2], cplx_t v[2])
{
    real_t n0 = hypot(cabs(M[0][0]), cabs(M[0][1]));
    real_t n1 = hypot(cabs(M[1][0]), cabs(M[1][1]));
    size_t row = n0 >= n1 ? 0 : 1;
    real_t norm = fmax(n0, n1);
    v[0] = norm == 0.0 ? 1.0 : -M[row][1]/norm;
    v[1] = norm == 0.0 ? 0.0 :  M[row][0]/norm;
}

/** 自由面匹配牵引，刚性面匹配位移 */
static void boundary_columns(const MODEL1D_STATE *mstat, size_t iy, bool rigid, cplx_t U[2][2], cplx_t D[2][2])
{
    if(rigid){
        grt_get_layer_receiver_PSV(mstat, iy, WAVE_UP, false, U);
        grt_get_layer_receiver_PSV(mstat, iy, WAVE_DOWN, false, D);
    } else {
        grt_get_layer_impedance_PSV(mstat, iy, WAVE_UP, U);
        grt_get_layer_impedance_PSV(mstat, iy, WAVE_DOWN, D);
    }
}

/**
 * Rayleigh 波参考面匹配，特殊边界直接使用位移或牵引条件
 * @param[in,out]  mstat    模型状态
 * @param[in]      cphase   相速度
 * @param[in]      iref     参考层
 * @param[out]     psec     久期函数值
 * @param[out]     wave     参考面下侧振幅，可为空
 * @param[out]     other    参考面上侧或有限层底面振幅，可为空
 * @param[in,out]  path     参考面类型和可选的回代数组
 */
static void grt_secular_state_Rayl(MODEL1D_STATE *mstat, real_t cphase, size_t iref, cplx_t *psec,
                                   cplx_t wave[GRT_RAYL_DIM], cplx_t other[GRT_RAYL_DIM], MODAL_PATH *path)
{
    MODEL1D *mod1d = mstat->mod1d;
    bool top_free = mod1d->topbound == GRT_BOUND_FREE;
    bool top_halfspace = mod1d->topbound == GRT_BOUND_HALFSPACE;
    bool bottom_halfspace = mod1d->botbound == GRT_BOUND_HALFSPACE;
    bool single_upper_halfspace = mod1d->n == 2 && top_halfspace;
    real_t k = creal(mstat->omega)/cphase;
    grt_update_mod1d_state_k(mstat, k, GRT_WAVE_PSV);

    // 没有有限夹层时，直接对半空间衰减波施加界面连续条件或有限边界条件
    if(single_upper_halfspace && mod1d->isLiquid[0] && (!bottom_halfspace || mod1d->isLiquid[1])){
        // 单一声学半空间的有限端点，或两个声学半空间直接接触，均无离散俘获模态
        if(bottom_halfspace){
            *psec = cphase*((mstat->layers[0].a/mstat->omega)/mod1d->Rho[0] + (mstat->layers[1].a/mstat->omega)/mod1d->Rho[1]);
        } else if(mod1d->botbound == GRT_BOUND_RIGID){
            *psec = cphase*(mstat->layers[0].a/mstat->omega);
        } else {
            *psec = 1.0;
        }
        return;
    }
    if(single_upper_halfspace && !(bottom_halfspace && (mod1d->isLiquid[0] || mod1d->isLiquid[1]))){
        // 无有限夹层时，固固界面两侧的总位移相同
        cplx_t match[2][2], lower[2][2];
        bool rigid = mod1d->botbound == GRT_BOUND_RIGID;
        boundary_columns(mstat, 0, rigid, match, lower);
        if(bottom_halfspace){
            grt_get_layer_impedance_PSV(mstat, 1, WAVE_DOWN, lower);
            grt_cmat2x2_sub(match, lower, match);
        }
        real_t scale = rigid ? 1.0 : cabs(mstat->layers[0].mu)*k;
        *psec = (match[0][0]*match[1][1] - match[0][1]*match[1][0])/(scale*scale);
        if(wave && other){
            null_vector(match, other);
            if(bottom_halfspace){
                memcpy(wave + 2, other, 2*sizeof(cplx_t));
            }
        }
        return;
    }
    if(single_upper_halfspace){
        iref = 1;
    }

    bool *isLiquid = mod1d->isLiquid;
    real_t *Va = mod1d->Va;
    real_t *Vb = mod1d->Vb;
    real_t *Thk = mod1d->Thk;
    path->mixed = iref > 0 && isLiquid[iref] != isLiquid[iref - 1];
    bool solid = !isLiquid[iref] && !path->mixed;
    bool last_finite_layer = iref + 2 == mod1d->n && !bottom_halfspace;
    path->bottom_reference = solid && last_finite_layer && !(iref == 0 && top_free);
    bool match_top = solid && iref == 0 && !top_halfspace && !path->bottom_reference && cphase < Vb[0];
    grt_GRT_matrix_Rayl(mstat, iref, match_top, path);

    // 界面两侧均为固体
    if(solid){
        cplx_t Det[2][2] = GRT_INIT_ZERO_2x2_MATRIX;
        real_t scale = 1.0;
        if(path->bottom_reference){
            // 在有限层底面匹配，避免使用底界反射矩阵的极点
            cplx_t upper[2][2], lower[2][2], delayed[2][2], U[2][2], D[2][2];
            grt_get_layer_delay_PSV(mstat, iref, Thk[iref], U, D);
            grt_cmat2x2_mul(D, mstat->M_FA.RU, delayed);
            grt_cmat2x2_mul(delayed, U, delayed);
            bool rigid = mod1d->botbound == GRT_BOUND_RIGID;
            boundary_columns(mstat, iref, rigid, upper, lower);
            grt_cmat2x2_mul(lower, delayed, Det);
            grt_cmat2x2_add(upper, Det, Det);
            if(!rigid){
                scale = cabs(mstat->layers[iref].mu)*k;
            }
            if(wave && other){
                null_vector(Det, other);
                grt_cmat2x1_mul(delayed, other, other + 2);
                grt_cmat2x1_mul(U, other, wave);
                grt_cmat2x1_mul(mstat->M_FA.RU, wave, wave + 2);
            }
        } else {
            if(match_top){
                cplx_t upper[2][2], lower[2][2];
                boundary_columns(mstat, 0, !top_free, upper, lower);
                grt_cmat2x2_mul(upper, mstat->M_BL.RD, Det);
                grt_cmat2x2_add(lower, Det, Det);
                if(top_free){
                    scale = cabs(mstat->layers[0].mu)*k;
                }
            } else {
                grt_cmat2x2_mul(mstat->M_FA.RU, mstat->M_BL.RD, Det);
                grt_cmat2x2_one_sub(Det);
            }
            if(wave){
                null_vector(Det, wave + 2);
                grt_cmat2x1_mul(mstat->M_BL.RD, wave + 2, wave);
            }
        }
        *psec = (Det[0][0]*Det[1][1] - Det[0][1]*Det[1][0])/(scale*scale);
    }
    else if(!path->mixed){
        *psec = 1.0 - mstat->M_FA.RU[0][0]*mstat->M_BL.RD[0][0];
        // 返回对应的波场振幅
        if(wave != NULL){
            wave[2] = 1.0;
            wave[3] = 0.0;
            wave[0] = mstat->M_BL.RD[0][0];
            wave[1] = 0.0;
        }
    }
    // 界面两侧为液固/固液，此时 iref >= 1
    // Qin * diag{RU, RD} - Qout
    else {
        cplx_t Qin[3][3] = {0}, Qout[3][3] = {0};
        grt_Q_mat3x3_ls_PSV(mstat, iref, Qin, Qout);
        cplx_t R3[3][3] = {0};
        // 上部递推已将反射矩阵移至固液参考面上侧
        const cplx_t (*RU_FA_delay)[2] = mstat->M_FA.RU;
        bool fluid_above = isLiquid[iref-1];
        size_t fluid = fluid_above ? iref-1 : iref;
        size_t solid = fluid_above ? iref : iref-1;
        real_t cref = fmin(Va[fluid], Vb[solid]);
        const cplx_t (*R)[2] = fluid_above ? mstat->M_BL.RD : RU_FA_delay;
        R3[0][0] = fluid_above ? RU_FA_delay[0][0] : mstat->M_BL.RD[0][0];
        for(int j = 0; j < 2; ++j){
            for(int l = 0; l < 2; ++l){
                R3[j+1][l+1] = R[j][l];
            }
        }
        if(cphase < cref){
            grt_cmatmxn_mul(3, 3, 3, Qin, R3, R3);
            grt_cmatmxn_sub(3, 3, R3, Qout, R3);
            // 公式推导可证明，由于 Qin 和 Qout 在 [2][0] 恒为 0 
            // 再结合原始的分块矩阵 R3 的特点，此时计算结果也在 [2][0] 位置恒为 0
        } else {
            cplx_t RT[3][3] = {0};
            grt_RT_mat3x3_ls_PSV(mstat, iref, RT);
            grt_cmatmxn_mul(3, 3, 3, RT, R3, R3);
            for(int i = 0; i < 3; ++i){
                for(int j = 0; j < 3; ++j){
                    if(i == j){
                        R3[i][j] = 1.0 - R3[i][j];
                    } else {
                        R3[i][j] = - R3[i][j];
                    }
                }
            }
        }

        // 3x3 矩阵行列式
        *psec =  R3[0][0] * (R3[1][1] * R3[2][2] - R3[1][2] * R3[2][1])
               - R3[0][1] * (R3[1][0] * R3[2][2] - R3[1][2] * R3[2][0])
               + R3[0][2] * (R3[1][0] * R3[2][1] - R3[1][1] * R3[2][0]);

        // 适当调整幅值
        if(cphase < cref){
            // 液体列含一阶波数，两行牵引各含一阶阻抗
            real_t z = cabs(mstat->layers[solid].mu)*k;
            *psec /= k*z*z;
        }

        // 返回对应的波场振幅
        if(wave != NULL && other != NULL){
            // 选取叉积模最大的两行，避免界面处的零行和复数分量相消
            cplx_t tmp[3] = {0};
            real_t best = 0.0;
            for(size_t j = 0; j < 3; ++j){
                const cplx_t *u = R3[j];
                const cplx_t *v = R3[(j + 1)%3];
                cplx_t cross[3] = {u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0]};
                real_t norm = hypot(cabs(cross[0]), hypot(cabs(cross[1]), cabs(cross[2])));
                if(norm > best){
                    for(size_t l = 0; l < 3; ++l){
                        tmp[l] = cross[l]/norm;
                    }
                    best = norm;
                }
            }
            if(best == 0.0){
                GRTRaiseError("Cannot recover a nonzero mode at the fluid-solid interface.");
            }

            if(isLiquid[iref-1]){
                wave[2] = tmp[1];
                wave[3] = tmp[2];
                grt_cmat2x1_mul(mstat->M_BL.RD, wave + 2, wave);
                other[0] = tmp[0];
                other[1] = 0.0;
                other[2] = RU_FA_delay[0][0] * tmp[0];
                other[3] = 0.0;
            } else {
                wave[2] = tmp[0];
                wave[3] = 0.0;
                wave[0] = mstat->M_BL.RD[0][0] * tmp[0];
                wave[1] = 0.0;
                other[0] = tmp[1];
                other[1] = tmp[2];
                grt_cmat2x1_mul(RU_FA_delay, other, other + 2);
            }
        }
    }

    return;
}


void grt_secular_state(MODEL1D_STATE *mstat, real_t cphase, size_t iref, DISPER_TYPE wtype,
                       cplx_t *psec, cplx_t *wave, cplx_t *other, MODAL_PATH *path)
{
    MODAL_PATH local = {0};
    if(!path){
        path = &local;
    } else {
        *path = (MODAL_PATH){.layers = path->layers};
    }
    mstat->neval++;
    if(wtype == GRT_DISPERSION_RAYL){
        grt_secular_state_Rayl(mstat, cphase, iref, psec, wave, other, path);
    } else if(wtype == GRT_DISPERSION_LOVE){
        grt_update_mod1d_state_k(mstat, creal(mstat->omega)/cphase, GRT_WAVE_SH);
        grt_GRT_matrix_Love(mstat, iref, path);
        *psec = 1.0 - mstat->M_FA.RUL*mstat->M_BL.RDL;
        if(wave){
            wave[0] = mstat->M_BL.RDL;
            wave[1] = 1.0;
        }
    } else {
        GRTRaiseError("Wrong execution.");
    }
}

void grt_secular_function(
    MODEL1D_STATE *mstat, const real_t cphase, const size_t iref, const DISPER_TYPE wtype, cplx_t *psec)
{
    grt_secular_state(mstat, cphase, iref, wtype, psec, NULL, NULL, NULL);
}


bool grt_next_love_section(const MODEL1D *model, size_t *cursor, MODEL1D *section)
{
    size_t n = model->botbound == GRT_BOUND_HALFSPACE ? model->n : model->n - 1;
    size_t first = *cursor;
    while(first < n && model->isLiquid[first]){
        ++first;
    }
    if(first >= n){
        return false;
    }
    size_t end = first + 1;
    while(end < n && !model->isLiquid[end]){
        ++end;
    }
    *cursor = end;
    // 与液层相接的一端取自由边界，有限底界面仍按约定位于占位行的顶面
    *section = (MODEL1D){
        .n = end - first + (end < model->n), .omgref = model->omgref,
        .topbound = first == 0 ? model->topbound : GRT_BOUND_FREE,
        .botbound = end == n ? model->botbound : GRT_BOUND_FREE,
        .Thk = model->Thk + first, .Dep = model->Dep + first, .Va = model->Va + first, .Vb = model->Vb + first,
        .Rho = model->Rho + first, .isLiquid = model->isLiquid + first,
    };
    return true;
}

/** 计算用于选择 GRT 参考层的久期函数残差 */
static real_t reference_residual(MODEL1D_STATE *mstat, DISPER_TYPE wtype, real_t c, size_t iref, bool mixed)
{
    cplx_t sec;
    grt_secular_function(mstat, c, iref, wtype, &sec);
    if(!mixed){
        return cabs(sec);
    }
    // 含液层时用邻近相速度处的函数变化量归一化，避免界面行列式整体很小而误选
    cplx_t neighbor;
    grt_secular_function(mstat, c*(1.0 - 1e-5), iref, wtype, &neighbor);
    real_t change = cabs(neighbor - sec);
    return change > 0.0 ? cabs(sec)/change : INFINITY;
}

static void build_section_iref(MODEL1D_STATE *mstat, DISPER_TYPE wtype, real_t rtol, EIGENV *eigv)
{
    if(eigv->c_roots_iref != NULL || eigv->n == 0){
        return;
    }
    MODEL1D *mod1d = mstat->mod1d;
    size_t nmaterial = mod1d->botbound == GRT_BOUND_HALFSPACE ? mod1d->n : mod1d->n - 1;
    bool mixed = wtype == GRT_DISPERSION_RAYL && memchr(mod1d->isLiquid, true, nmaterial*sizeof(bool)) != NULL;
    size_t first_reference = mod1d->topbound == GRT_BOUND_HALFSPACE && mod1d->n > 2 ? 1 : 0;
    size_t nreference = mod1d->n > 1 ? mod1d->n - 1 : 1;
    if(wtype == GRT_DISPERSION_RAYL && mod1d->botbound == GRT_BOUND_HALFSPACE && mod1d->n > 1 &&
       mod1d->isLiquid[nreference] != mod1d->isLiquid[nreference - 1]){
        nreference = mod1d->n;
    }
    eigv->c_roots_iref = GRT_SAFE_CALLOC(eigv->n, sizeof(size_t));

    // 优先按速度选层，仅在候选层久期函数未达阈值时遍历其余适用层
    bool high_precision = GRT_USE_HIGH_PRECISION;
    GRT_USE_HIGH_PRECISION = true;
    for(size_t ic = 0; ic < eigv->n; ++ic){
        real_t cphase = eigv->c_roots[ic];
        real_t vbest = 0.0;
        size_t candidate = mod1d->n;
        for(size_t iref = first_reference; iref < nreference; ++iref){
            if(wtype == GRT_DISPERSION_LOVE && mod1d->isLiquid[iref]){
                continue;
            }
            if(cphase < grt_secular_function_cbegin(mstat, iref, wtype)){
                continue;
            }
            // 无更近的较低层速度时保留首个适用层，全固体 Rayleigh 波对应自由表面
            if(candidate == mod1d->n){
                candidate = iref;
            }
            real_t velocity = mod1d->isLiquid[iref] ? mod1d->Va[iref] : mod1d->Vb[iref];
            if(velocity < cphase && velocity > vbest){
                vbest = velocity;
                candidate = iref;
            }
        }
        if(candidate == mod1d->n){
            continue;
        }

        eigv->c_roots_iref[ic] = candidate;
        real_t best = reference_residual(mstat, wtype, cphase, candidate, mixed);
        if(best < rtol){
            continue;
        }

        // 回退到久期函数模最小的适用层，复用已计算的候选层结果
        best = fmin(best, INFINITY);
        for(size_t iref = first_reference; iref < nreference; ++iref){
            if(wtype == GRT_DISPERSION_LOVE && mod1d->isLiquid[iref]){
                continue;
            }
            if(cphase < grt_secular_function_cbegin(mstat, iref, wtype)){
                continue;
            }
            if(iref == candidate){
                continue;
            }
            real_t residual = reference_residual(mstat, wtype, cphase, iref, mixed);
            if(residual < best){
                best = residual;
                eigv->c_roots_iref[ic] = iref;
            }
        }
    }
    GRT_USE_HIGH_PRECISION = high_precision;
}

void grt_build_eigenv_iref(MODEL1D_STATE *mstat, DISPER_TYPE wtype, real_t rtol, EIGENV *eigv)
{
    MODEL1D *model = mstat->mod1d;
    size_t n = model->botbound == GRT_BOUND_HALFSPACE ? model->n : model->n - 1;
    if(wtype != GRT_DISPERSION_LOVE || memchr(model->isLiquid, true, n*sizeof(bool)) == NULL){
        build_section_iref(mstat, wtype, rtol, eigv);
        return;
    }
    if(eigv->c_roots_iref != NULL || eigv->n == 0){
        return;
    }
    eigv->c_roots_iref = GRT_SAFE_CALLOC(eigv->n, sizeof(size_t));
    // 无参考层的频散文件按节点计数恢复模态所属区段，再仅在该区段内选择参考层
    for(size_t ic = 0; ic < eigv->n; ++ic){
        real_t c = eigv->c_roots[ic];
        size_t cursor = 0;
        MODEL1D section;
        real_t best = INFINITY;
        while(grt_next_love_section(model, &cursor, &section)){
            real_t limit = section.topbound == GRT_BOUND_HALFSPACE ? section.Vb[0] : INFINITY;
            if(section.botbound == GRT_BOUND_HALFSPACE){
                limit = fmin(limit, section.Vb[section.n - 1]);
            }
            if(c >= limit){
                continue;
            }
            real_t width = 4.0*GRT_EIGENV_DELTA_XTOL*fmax(1.0, c);
            size_t low = grt_delta_love_count(&section, creal(mstat->omega), fmax(c*0.5, c - width));
            size_t high = grt_delta_love_count(&section, creal(mstat->omega), fmin(c + width, nextafter(limit, 0.0)));
            real_t residual = fabs(grt_delta_love_secular(&section, creal(mstat->omega), c, NULL));
            if(high == low && residual >= best){
                continue;
            }
            EIGENV root = {.n = 1, .c_roots = &c};
            MODEL1D_STATE *state = grt_init_mod1d_state(&section);
            grt_update_mod1d_state_omega(state, mstat->omega, true);
            build_section_iref(state, wtype, rtol, &root);
            eigv->c_roots_iref[ic] = (size_t)(section.Vb - model->Vb) + root.c_roots_iref[0];
            GRT_SAFE_FREE_PTR(root.c_roots_iref);
            grt_free_mod1d_state(state);
            best = residual;
            if(high > low){
                break;
            }
        }
    }
}
