/**
 * @file   ptam_integ.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-16
 *
 * 主积分末点之后的离散波数续积分与峰谷平均
 */

#include "grt/integral/bak/bessel_coef.h"
#include "grt/integral/bak/ptam_integ.h"
#include "grt/integral/bak/converg/converg.h"
#include "grt/integral/bak/converg/ptam.h"
#include "grt/integral/iostats.h"

/** 位移和各空间导数分别累加，独立判断是否完成 */
typedef struct {
    cplxIntegGrid prev;               ///< 上一采样点的被积函数值
    GRT_CONVERG_PTAM_SERIES series;   ///< 当前积分的峰谷序列
    bool done;                        ///< 是否已完成峰谷平均
} PTAM_INTEG;

/**
 * 用相邻采样值计算梯形增量，收齐峰谷后用平均值替换当前积分
 *
 * @param[in,out]  seq      位移或某一空间导数的续积分状态
 * @param[in]      k        右端点波数
 * @param[in,out]  sample   右端点的被积函数值，原地转换为梯形增量
 * @param[in,out]  sum      当前震中距的积分结果
 * @param[out]     extrema  峰谷统计文件，不记录时为 NULL
 */
static void accumulate_ptam(PTAM_INTEG *seq, real_t k, cplxIntegGrid sample, cplxIntegGrid sum, FILE *extrema)
{
    // 直接由被积函数求增量，避免两个接近的积分值相减
    GRT_LOOP_IntegGrid(im, v){
        cplx_t right = sample[im][v];
        sample[im][v] = 0.5*(seq->prev[im][v] + right);
        seq->prev[im][v] = right;
    }

    seq->done = grt_ptam_collect(&seq->series, sum, sample, k);
    if(!seq->done){
        grt_accumulate_grid(sample, 1.0, sum);
        return;
    }

    if(extrema != NULL){
        grt_write_stats_ptam(extrema, seq->series.positions, seq->series.values);
    }
    grt_ptam_average(&seq->series, sum);
}

void grt_ptam_integrate(
    MODEL1D_STATE *mstat, real_t k0, real_t dk, size_t nr, const real_t *rs,
    const GRT_CONVERG_METHODS *converg, K_INTEG *K, GRT_KernelFunc kerfunc)
{
    if(nr == 0 || dk <= 0.0){
        return;
    }

    size_t *active = GRT_SAFE_MALLOC(nr * sizeof(*active));
    size_t nactive = 0;
    for(size_t ir = 0; ir < nr; ++ir){
        if(!GRT_IS_ZERO(rs[ir])){
            active[nactive++] = ir;
        }
    }
    if(nactive == 0){
        GRT_SAFE_FREE_PTR(active);
        return;
    }

    // 位移、深度导数和径向导数共用同一套续积分流程，分别判断完成状态
    enum { DISP, DEPTH, RADIAL };
    cplxIntegGrid *sums[] = {K->sumJ, K->sumJz, K->sumJr};
    const int nseries = K->calc_upar ? 3 : 1;
    const int output = K->calc_upar ? DEPTH : DISP;
    const GRT_CONVERG_PTAM_STATS *ptam = converg->ptam;
    PTAM_INTEG *integ = GRT_SAFE_CALLOC(nr*nseries, sizeof(*integ));
    realIntegGrid (*positions)[GRT_PTAM_EXTREMA_COUNT] = NULL;
    if(ptam != NULL){
        positions = GRT_SAFE_CALLOC(nr, sizeof(*positions));
    }

    for(size_t ik = 0; nactive > 0; ++ik){
        real_t k = k0 + ik*dk;
        kerfunc(mstat, k, K->QWV, K->calc_upar, K->QWVz);
        grt_converg_modify_kernel(converg, GRT_CONVERG_MASK_MODIFY_KERNEL, k, K->QWV, K->calc_upar, K->QWVz);

        for(size_t i = 0; i < nactive; ){
            size_t ir = active[i];
            GRT_BESSEL_COEF coef;
            grt_bessel_coef(k, rs[ir], K->calc_upar, &coef);
            bool done = true;
            for(int d = 0; d < nseries; ++d){
                PTAM_INTEG *seq = &integ[ir*nseries + d];
                if(seq->done){
                    continue;
                }
                const cplx_t (*kernel)[GRT_CHANNEL_NUM] = (d == DEPTH) ? K->QWVz : K->QWV;
                if(ik == 0){
                    // 主积分末点只提供第一个梯形的左端值
                    realIntegGrid *record = (ptam != NULL && d == output) ? positions[ir] : NULL;
                    grt_ptam_prepare(&seq->series, rs[ir], dk, record);
                    grt_int_Pk_coef(&coef, kernel, d == RADIAL, seq->prev);
                    done = false;
                    continue;
                }

                FILE *extrema = NULL;
                if(seq->series.positions != NULL){
                    grt_write_stats(ptam[ir].kernel, k, kernel);
                    extrema = ptam[ir].extrema;
                }
                grt_int_Pk_coef(&coef, kernel, d == RADIAL, K->SUM);
                accumulate_ptam(seq, k, K->SUM, sums[d][ir], extrema);
                if(!seq->done){
                    done = false;
                }
            }

            if(done){
                active[i] = active[--nactive];
            } else {
                ++i;
            }
        }
    }

    GRT_SAFE_FREE_PTR(integ);
    GRT_SAFE_FREE_PTR(positions);
    GRT_SAFE_FREE_PTR(active);
}
