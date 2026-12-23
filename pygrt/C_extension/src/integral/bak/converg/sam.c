/**
 * @file   sam.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-12
 *
 *     半解析类方法
 */

#include <string.h>

#include "grt/integral/bak/bessel_coef.h"
#include "grt/integral/bak/converg/sam.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/kernel.h"
#include "grt/static/static_layer.h"
#include "grt/static/static_source.h"

/**
 * 分离传播因子 exp(-k*h)，展开 P(hr) M P(hs) S，P(d) = [[1, 2*delta*k*d], [0, 1]]
 *
 * @param[in]  mstat  当前频率的模型状态
 * @param[in]  S      单力源已包含测度 k 的震源系数
 * @param[in]  M      界面处 P-SV 反射或透射矩阵，直达取单位阵
 * @param[in]  L      界面处 SH 系数
 * @param[in]  zi     界面深度，直达取场点深度
 * @param[in]  s      到达场点的传播方向，下行为 1，上行为 -1
 * @param[out] path   路径系数
 */
static void build_path(
    const MODEL1D_STATE *mstat, const cplxChnlGrid S, const cplx_t M[2][2], cplx_t L, real_t zi, int s, GRT_CONVERG_SAM_PATH *path)
{
    const MODEL1D *mod = mstat->mod1d;
    real_t hs = fabs(mod->depsrc - zi);
    real_t hr = fabs(mod->deprcv - zi);
    cplx_t dr = mstat->layers[mod->ircv].delta;
    cplx_t bs = 2.0*mstat->layers[mod->isrc].delta*hs;
    cplx_t br = 2.0*dr*hr;
    cplx_t fac = grt_static_kernel_scale(mstat);

    memset(path, 0, sizeof(*path));
    path->h = hs + hr;
    for(int im = 0; im < GRT_SRC_M_NUM; ++im){
        // 液体震源只计算爆炸源，液体段的 SV 和 SH 振幅由震源或界面系数置零
        if(mod->isLiquid[mod->isrc] && im != GRT_SRC_M_EX_INDEX){
            continue;
        }
        // 源点和场点均在自由地表时，DS 的扣除和解析校正系数均保持为零
        if(im == GRT_SRC_M_DS_INDEX && mod->topbound == GRT_BOUND_FREE && GRT_SAME_DEPTH(mod->depsrc, 0.0) && GRT_SAME_DEPTH(mod->deprcv, 0.0)){
            continue;
        }
        int p0 = GRT_SRC_M_INDEX_IS_FORCE(im) ? 0 : 1;
        cplx_t x = fac*S[im][0];
        cplx_t y = fac*S[im][1];
        cplx_t Y[3] = {M[1][0]*x + M[1][1]*y, M[1][0]*bs*y, 0.0};
        cplx_t X[3] = {M[0][0]*x + M[0][1]*y, M[0][0]*bs*y + br*Y[0], br*Y[1]};

        // 将各次幂的波幅投影为 q,w 和深度导数，导数多出的 k 在扣除和校正时计入
        for(int j = 0; j < 3; ++j){
            int p = p0 + j;
            path->C[p][im][0]  = X[j] - Y[j];
            path->C[p][im][1]  = -s*(X[j] + Y[j]);
            path->Cz[p][im][0] = s*(-X[j] + (1.0 + 2.0*dr)*Y[j]);
            path->Cz[p][im][1] = X[j] + (1.0 - 2.0*dr)*Y[j];
        }
        path->C[p0][im][2]  = fac*L*S[im][2];
        path->Cz[p0][im][2] = -s*path->C[p0][im][2];
    }
    // 刚性边界上的位移恒为零，仅处理深度导数
    if(grt_is_rigid_receiver(mod)){
        memset(path->C, 0, sizeof(path->C));
    }
}

void grt_sam_prepare(const MODEL1D_STATE *mstat, GRT_CONVERG_SAM_PATHS *sam)
{
    const MODEL1D *mod = mstat->mod1d;
    size_t upper = GRT_MIN(mod->isrc, mod->ircv);
    size_t lower = GRT_MAX(mod->isrc, mod->ircv);
    sam->npath = 0;
    if(lower - upper > 2){
        return;
    }

    // 相邻层仅取一次透射，液体向固体透射的静态主项为零
    bool adjacent = lower - upper == 2;
    if(adjacent && mod->isLiquid[mod->isrc] && !mod->isLiquid[mod->ircv]){
        return;
    }

    // 取 k=0 消去静态反射透射矩阵中的层内传播项
    MODEL1D_STATE local = *mstat;
    cplxChnlGrid SD, SU;
    local.k = 0.0;
    grt_static_source_coef(&local, SD, SU);
    RT_MATRIX M;
    if(adjacent){
        size_t i = upper + 1;
        grt_static_RT_matrix_PSV(&local, i, &M);
        grt_static_RT_matrix_SH(&local, i, &M);
        if(mod->ircvup){
            build_path(&local, SU, M.TU, M.TUL, mod->Dep[i], -1, &sam->paths[0]);
        } else {
            build_path(&local, SD, M.TD, M.TDL, mod->Dep[i],  1, &sam->paths[0]);
        }
        sam->npath = 1;
        return;
    }

    // 同层取直达波和上下界面的一次反射，固液界面从固体侧看等效自由面，从液体侧看等效刚性面
    size_t top = upper - 1;
    size_t bot = lower + 1;
    grt_reset_RT_matrix(&M);
    int s = mod->ircvup ? -1 : 1;
    build_path(&local, mod->ircvup ? SU : SD, M.TD, M.TDL, mod->deprcv, s, &sam->paths[sam->npath++]);
    if(top > 0 || mod->topbound != GRT_BOUND_HALFSPACE){
        if(top == 0){
            grt_static_topbound_RU_PSV(&local);
            grt_static_topbound_RU_SH(&local);
        } else {
            grt_static_RT_matrix_PSV(&local, top, &local.M_top);
            grt_static_RT_matrix_SH(&local, top, &local.M_top);
        }
        build_path(&local, SU, local.M_top.RU, local.M_top.RUL, mod->Dep[top], 1, &sam->paths[sam->npath++]);
    }
    if(bot < mod->n){
        if(bot == mod->n - 1){
            grt_static_botbound_RD_PSV(&local);
            grt_static_botbound_RD_SH(&local);
        } else {
            grt_static_RT_matrix_PSV(&local, bot, &local.M_bot);
            grt_static_RT_matrix_SH(&local, bot, &local.M_bot);
        }
        build_path(&local, SD, local.M_bot.RD, local.M_bot.RDL, mod->Dep[bot], -1, &sam->paths[sam->npath++]);
    }
}

void grt_sam_subtract(const GRT_CONVERG_SAM_PATHS *sam, real_t k, cplxChnlGrid QWV, bool calc_upar, cplxChnlGrid QWVz)
{
    for(size_t i = 0; i < sam->npath; ++i){
        const GRT_CONVERG_SAM_PATH *path = &sam->paths[i];
        real_t e = exp(-k*path->h);
        GRT_LOOP_ChnlGrid(im, c){
            // 系数按解析积分的幂次存放，矩源的测度 k 仍由 Bessel 积分计入
            int p0 = GRT_SRC_M_INDEX_IS_FORCE(im) ? 0 : 1;
            cplx_t v = path->C[3][im][c];
            cplx_t z = path->Cz[3][im][c];
            for(int p = 2; p >= p0; --p){
                v = v*k + path->C[p][im][c];
                if(calc_upar){
                    z = z*k + path->Cz[p][im][c];
                }
            }
            QWV[im][c] -= e*v;
            if(calc_upar){
                QWVz[im][c] -= k*e*z;
            }
        }
    }
}

void grt_sam_subtract_k0(
    const GRT_CONVERG_SAM_PATHS *sam, cplxChnlGrid QWV0, cplxChnlGrid QWV1, bool calc_upar, cplxChnlGrid QWVz1)
{
    // 位移扣除 exp(-k*h)*(C0 + k*C1 + ...)，深度导数多一个 k
    for(size_t i = 0; i < sam->npath; ++i){
        const GRT_CONVERG_SAM_PATH *path = &sam->paths[i];
        GRT_LOOP_ChnlGrid(im, c){
            QWV0[im][c] -= path->C[0][im][c];
            QWV1[im][c] -= path->C[1][im][c] - path->h * path->C[0][im][c];
            if(calc_upar){
                QWVz1[im][c] -= path->Cz[0][im][c];
            }
        }
    }
}

void grt_sam_correction(size_t nr, const real_t *rs, real_t dk, const GRT_CONVERG_SAM_PATHS *sam, K_INTEG *K)
{
    for(size_t i = 0; i < sam->npath; ++i){
        const GRT_CONVERG_SAM_PATH *path = &sam->paths[i];
        for(size_t ir = 0; ir < nr; ++ir){
            // 源点与场点重合时与数值积分一致，跳过奇异点
            if(GRT_IS_ZERO(sam->paths[0].h) && GRT_IS_ZERO(rs[ir])){
                continue;
            }
            GRT_BESSEL_COEF coef[5];
            grt_bessel_moments(path->h, rs[ir], dk, coef);
            for(int p = 0; p < 4; ++p){
                grt_accumulate_term(&coef[p], path->C[p], false, 1.0, K->sumJ[ir]);
                if(K->calc_upar){
                    grt_accumulate_term(&coef[p],   path->C[p],  true,  1.0, K->sumJr[ir]);
                    grt_accumulate_term(&coef[p+1], path->Cz[p], false, 1.0, K->sumJz[ir]);
                }
            }
        }
    }
}
