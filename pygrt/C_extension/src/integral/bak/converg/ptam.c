/**
 * @file   ptam.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 *
 * 以下代码实现的是 峰谷平均法 ，参考：
 *
 *         1. 张海明. 2021. 地震学中的Lamb问题（上）. 科学出版社
 *         2. Zhang, H. M., Chen, X. F., & Chang, S. (2003).
 *               An efficient numerical method for computing synthetic seismograms
 *               for a layered half-space with sources and receivers at close or same depths.
 *               Seismic motion, lithospheric structures, earthquake and volcanic sources:
 *               The Keiiti Aki volume, 467-486.
 *
 */

#include "grt/integral/bak/converg/ptam.h"

/**
 * 在等间距三点上寻找积分曲线的转折点，中心点对应 t=0，左右点对应 t=-1,1
 * 相邻复增量反向时，在实轴上最小化二次插值导数 |b+2at|，再用该位置计算复数积分值
 *
 * @param[in]   left    左区间增量
 * @param[in]   right   右区间增量
 * @param[in]   center  中间点的积分值
 * @param[out]  t       相对于中间点的偏移量，以 dk 为单位
 * @param[out]  value   转折点的积分值
 * @return              是否找到转折点
 */
static inline bool find_extremum(cplx_t left, cplx_t right, cplx_t center, real_t *t, cplx_t *value)
{
    if(creal(conj(left)*right) > 0.0){
        return false;
    }
    cplx_t a = 0.5*(right - left);
    cplx_t b = 0.5*(right + left);
    // 增量反向时顶点在中心点左右半步内，极弱分量的内积可能下溢
    real_t offset = (a == 0.0) ? 0.0 : -0.5*creal(b/a);
    if(fabs(offset) > 0.5){
        return false;
    }
    *t = offset;
    *value = center + *t*(b + *t*a);
    return true;
}

void grt_ptam_prepare(GRT_CONVERG_PTAM_SERIES *series, real_t r, real_t dk, realIntegGrid *positions)
{
    // 每个分量最多等待半个振荡周期再加 5 个采样点
    series->dk = dk;
    series->waits_max = (size_t)ceil(PI/(r*dk)) + 5;
    series->positions = positions;
}

bool grt_ptam_collect(GRT_CONVERG_PTAM_SERIES *series, const cplxIntegGrid center, const cplxIntegGrid right, real_t k)
{
    bool done = true;
    GRT_LOOP_IntegGrid(im, v){
        if(GRT_SRC_M_ORDERS[im] == 0 && v != 0 && v != 2){
            continue;
        }
        size_t n = series->count[im][v];
        if(n == GRT_PTAM_EXTREMA_COUNT){
            continue;
        }

        size_t waits = series->waits[im][v];
        if(waits >= 2){
            // 没有明显转折且等待过久时，直接取中间点
            real_t t = 0.0;
            cplx_t value = center[im][v];
            if(find_extremum(series->delta[im][v], right[im][v], center[im][v], &t, &value) || waits >= series->waits_max){
                if(series->positions != NULL){
                    series->positions[n][im][v] = k + (t - 1.0)*series->dk;
                }
                series->values[n][im][v] = value;
                ++n;
                series->count[im][v] = n;
                waits = 0;
            }
        }
        series->delta[im][v] = right[im][v];
        series->waits[im][v] = waits + 1;
        if(n < GRT_PTAM_EXTREMA_COUNT){
            done = false;
        }
    }
    return done;
}

void grt_ptam_average(GRT_CONVERG_PTAM_SERIES *series, cplxIntegGrid sum)
{
    for(size_t n = GRT_PTAM_EXTREMA_COUNT; n > 1; --n){
        for(size_t i = 0; i < n-1; ++i){
            GRT_LOOP_IntegGrid(im, v){
                series->values[i][im][v] = 0.5*(series->values[i][im][v] + series->values[i+1][im][v]);
            }
        }
    }
    GRT_LOOP_IntegGrid(im, v){
        sum[im][v] = series->values[0][im][v];
    }
}

void grt_write_stats_ptam(FILE *f0, const realIntegGrid *Kpt, const cplxIntegGrid *Fpt)
{
    for(int i = 0; i < GRT_PTAM_EXTREMA_COUNT; ++i){

        GRT_LOOP_IntegGrid(im, v){
            int modr = GRT_SRC_M_ORDERS[im];
            if(modr == 0 && v != 0 && v != 2){
                continue;
            }

            fwrite(&Kpt[i][im][v], sizeof(real_t),  1, f0);
            fwrite(&Fpt[i][im][v], sizeof(cplx_t), 1, f0);
        }
    }
}
