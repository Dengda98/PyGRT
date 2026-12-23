/**
 * @file   static_grn.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-04-03
 *
 * 通过自适应波数积分和 DCM 尾项校正计算静态格林函数
 */

#include <string.h>

#include "grt/integral/integral.h"
#include "grt/static/static_grn.h"


/**
 * 合并各震中距的积分项，取实部得到静态格林函数
 *
 * @param[in]   nr    震中距个数
 * @param[in]   coef  公共比例因子
 * @param[in]   sumJ  积分结果
 * @param[out]  grn   三分量静态格林函数
 */
static void store_static_grn(size_t nr, cplx_t coef, const cplxIntegGrid sumJ[nr], realChnlGrid grn[nr])
{
    cplxChnlGrid u = {0};
    for(size_t ir = 0; ir < nr; ++ir){
        grt_merge_Pk(sumJ[ir], u);
        GRT_LOOP_ChnlGrid(im, c){
            if(GRT_SRC_M_ORDERS[im] == 0 && GRT_ZRT_CODES[c] == 'T'){
                continue;
            }
            grn[ir][im][c] = creal(coef * u[im][c]);
        }
    }
}

void grt_integ_static_grn(
    MODEL1D *mod1d, size_t nr, const real_t *rs, real_t kmax, real_t tol,
    bool calc_upar,
    realChnlGrid grn[nr],
    realChnlGrid grn_uiz[nr],
    realChnlGrid grn_uir[nr],
    const char *statsstr)
{
    GRTRaiseInfo("depsrc = %.3e, deprcv = %.3e", mod1d->depsrc, mod1d->deprcv);

    // 刚性边界上只求位移时，直接返回零位移，跳过波数积分
    if(!calc_upar && grt_is_rigid_receiver(mod1d)){
        GRTRaiseInfo("Rigid receiver, skipping integration, neval=0");
        memset(grn, 0, nr * sizeof(*grn));
        return;
    }

    // 二维网格中相同震中距只积分一次，按首次出现的顺序保存
    size_t uniq_nr = 0;
    real_t *uniq_rs = GRT_SAFE_CALLOC(nr, sizeof(real_t));
    size_t *rs_refidx = GRT_SAFE_CALLOC(nr, sizeof(size_t));
    for(size_t ir = 0; ir < nr; ++ir){
        size_t jr = 0;
        for( ; jr < uniq_nr; ++jr){
            if(fabs(uniq_rs[jr] - rs[ir]) < 1e-8){
                break;
            }
        }
        if(jr == uniq_nr){
            uniq_rs[uniq_nr++] = rs[ir];
        }
        rs_refidx[ir] = jr;
    }

    MODEL1D_STATE *mstat = grt_init_mod1d_state(mod1d);
    grt_update_mod1d_state_omega(mstat, 0.0, true);

    if(statsstr != NULL){
        GRTCheckMakeDir("stgrtstats");
        GRTCheckMakeDir(statsstr);
    }
    K_INTEG *Kint = grt_adaptive_integ(mstat, uniq_nr, uniq_rs, kmax, tol, calc_upar, statsstr, "");
    GRTRaiseInfo("kmax=%.3e, neval=%zu", kmax, mstat->neval);

    cplx_t src_mu = mstat->layers[mod1d->isrc].mu;
    cplx_t fac = 1.0 / (4.0*PI*src_mu);

    // 将积分结果记录到浮点数数组中
    store_static_grn(uniq_nr, fac, Kint->sumJ, grn);
    if(calc_upar){
        store_static_grn(uniq_nr, fac, Kint->sumJz, grn_uiz);
        store_static_grn(uniq_nr, fac, Kint->sumJr, grn_uir);
    }

    // 原地倒序恢复网格，避免覆盖尚未使用的去重结果
    if(nr != uniq_nr){
        for(size_t ir = nr; ir-- > 0; ){
            size_t idx = rs_refidx[ir];
            GRT_LOOP_ChnlGrid(im, c){
                grn[ir][im][c] = grn[idx][im][c];
                if(calc_upar){
                    grn_uiz[ir][im][c] = grn_uiz[idx][im][c];
                    grn_uir[ir][im][c] = grn_uir[idx][im][c];
                }
            }
        }
    }

    // 释放积分结果和模型状态
    grt_free_K_INTEG(Kint);
    grt_free_mod1d_state(mstat);

    GRT_SAFE_FREE_PTR(uniq_rs);
    GRT_SAFE_FREE_PTR(rs_refidx);
}
