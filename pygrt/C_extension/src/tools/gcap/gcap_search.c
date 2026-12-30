/**
 * @file   gcap_search.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-29
 *
 * 波形段内积、分组时移及双力偶机制搜索
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "grt/common/const.h"
#include "grt/common/radiation.h"
#include "gcap.h"

/**
 * 计算两个实数序列的内积
 *
 * @param[in]  a  第一个序列
 * @param[in]  b  第二个序列
 * @param[in]  n  参与计算的采样点数
 *
 * @return 对应采样点乘积之和
 */
static real_t dot(const real_t *a, const real_t *b, int n)
{
    real_t sum = 0;
    for(int i = 0; i < n; ++i) {
        sum += a[i] * b[i];
    }
    return sum;
}

void grt_gcap_prepare_groups(GCAP_STATION *sta)
{
    // 各深度复用同一块内存，累加前先清空
    for(int g = 0; g < GCAP_NGROUP; ++g) {
        GCAP_GROUP *group = &sta->group[g];
        if(group->nbasis > 0) {
            memset(group->gram, 0, sizeof(group->gram));
            memset(group->corr, 0, (size_t)(2 * group->lag + 1) * group->nbasis * sizeof(real_t));
        }
    }

    for(int j = 0; j < GCAP_NSEG; ++j) {
        const GCAP_SEGMENT *s = &sta->seg[j];
        if(s->effective == 0) {
            continue;
        }
        GCAP_GROUP *group = &sta->group[s->info->group];
        int limit = GRT_MIN(group->lag, s->n - 1);
        for(int k = 0; k < group->nbasis; ++k) {
            // 同组各段分别计算内积再加权求和，保留各自的窗长
            for(int l = 0; l <= k; ++l) {
                group->gram[k][l] += s->effective * dot(s->basis[k], s->basis[l], s->n);
                group->gram[l][k] = group->gram[k][l];
            }

            // 正时移表示合成波形向后移，只在重叠部分计算内积
            for(int m = -limit; m <= limit; ++m) {
                const real_t *obs = s->obs + GRT_MAX(m, 0);
                const real_t *syn = s->basis[k] + GRT_MAX(-m, 0);
                group->corr[(size_t)(m + group->lag) * group->nbasis + k] += s->effective * dot(obs, syn, s->n - abs(m));
            }
        }
    }
}

/**
 * 按基本源型顺序提取双力偶辐射系数，Pnl 和面波的 Z/R 共用一组系数
 *
 * @param[in]   sta        当前台站
 * @param[in]   mechanism  双力偶机制参数
 * @param[out]  coef       各时移组的辐射系数，使用参考标量矩
 */
static void station_coefficients(const GCAP_STATION *sta, const real_t *mechanism, real_t coef[GCAP_NGROUP][GCAP_NBASIS])
{
    realChnlGrid radiation = {0};
    grt_set_source_radiation(radiation, GRT_SYN_DC, false, GCAP_MREF, 1, 0, sta->az * DEG1, mechanism);
    for(int k = 0; k < GCAP_NBASIS; ++k) {
        coef[GCAP_PNL_ZR][k] = coef[GCAP_SURF_ZR][k] = radiation[GRT_SRC_M_DD_INDEX + k][0];
    }
    coef[GCAP_SURF_T][0] = radiation[GRT_SRC_M_DS_INDEX][2];
    coef[GCAP_SURF_T][1] = radiation[GRT_SRC_M_SS_INDEX][2];
}

/**
 * 搜索一组波形的加权互相关峰值，并列时优先选取绝对值较小的时移
 *
 * @param[in]   group  已合并各分量互相关的时移组
 * @param[in]   coef   本组辐射系数
 * @param[out]  shift  最佳时移，单位为采样点，搜索机制时可传入 NULL
 *
 * @return 带符号的互相关峰值
 */
static real_t peak_correlation(const GCAP_GROUP *group, const real_t *coef, int *shift)
{
    real_t peak = -INFINITY;
    int best = 0;
    const real_t *corr = group->corr;
    for(int m = -group->lag; m <= group->lag; ++m) {
        // T 使用两个基函数，Z/R 使用三个，固定内积长度便于编译器展开循环
        real_t sum = (group->nbasis == 2) ? dot(coef, corr, 2) : dot(coef, corr, GCAP_NBASIS);
        if(sum > peak || (sum == peak && abs(m) < abs(best))) {
            peak = sum;
            best = m;
        }
        corr += group->nbasis;
    }
    if(shift) {
        *shift = best;
    }
    return peak;
}

real_t grt_gcap_fit_station(const GCAP_STATION *sta, const GCAP_SOLUTION *sol, real_t energy, GCAP_FIT fits[GCAP_NSEG])
{
    int shifts[GCAP_NGROUP] = {0};
    real_t coef[GCAP_NGROUP][GCAP_NBASIS];
    station_coefficients(sta, sol->mechanism, coef);
    for(int g = 0; g < GCAP_NGROUP; ++g) {
        if(sta->group[g].nbasis > 0) {
            peak_correlation(&sta->group[g], coef[g], &shifts[g]);
        }
    }

    real_t total = 0;
    for(int j = 0; j < GCAP_NSEG; ++j) {
        const GCAP_SEGMENT *s = &sta->seg[j];
        if(s->effective == 0) {
            continue;
        }
        int group = s->info->group;
        real_t *syn = GRT_SAFE_CALLOC(s->n, sizeof(*syn));
        for(int k = 0; k < sta->group[group].nbasis; ++k) {
            real_t scale = sol->amplitude * coef[group][k];
            for(int n = 0; n < s->n; ++n) {
                syn[n] += scale * s->basis[k][n];
            }
        }

        // 按最佳时移对齐，窗外补零，移出观测窗的合成样本仍计入残差
        int shift = shifts[group];
        real_t error = 0;
        real_t norm  = 0;
        real_t cross = 0;
        real_t peak  = 0;
        for(int i = 0; i < s->n; ++i) {
            real_t d = s->obs[i];
            real_t g = syn[i];
            norm += g * g;
            peak = GRT_MAX(peak, GRT_MAX(fabs(g), fabs(d)));
            int k = i - shift;
            real_t aligned = (k >= 0 && k < s->n) ? syn[k] : 0;
            cross += d * aligned;
            error += (d - aligned) * (d - aligned);
            if(i + shift < 0 || i + shift >= s->n) {
                error += g * g;
            }
        }
        real_t cc = (norm > 0 && s->energy > 0) ? cross / sqrt(norm * s->energy) : NAN;

        // 各段共用全台网分母，累加后得到当前深度的归一化误差
        error = error * s->effective / energy;
        fits[j] = (GCAP_FIT){syn, shift, cc, error, peak};
        total += error;
    }
    return total;
}

/**
 * 固定深度和震源机制，解析求解最佳标量矩
 *
 * @param[in]      stations  台站和波形段
 * @param[in]      count     台站数量
 * @param[in]      energy    全台网加权观测能量
 * @param[in,out]  trial     候选机制，返回最佳振幅系数和归一化误差
 */
static void evaluate(const GCAP_STATION *stations, size_t count, real_t energy, GCAP_SOLUTION *trial)
{
    real_t cross = 0;
    real_t norm  = 0;
    for(size_t i = 0; i < count; ++i) {
        real_t coef[GCAP_NGROUP][GCAP_NBASIS];
        station_coefficients(&stations[i], trial->mechanism, coef);

        // 整段合成能量与时移无关，只有互相关需要逐时移搜索
        real_t station_norm  = 0;
        real_t station_cross = 0;
        for(int g = 0; g < GCAP_NGROUP; ++g) {
            const GCAP_GROUP *group = &stations[i].group[g];
            if(group->nbasis == 0) {
                continue;
            }
            for(int k = 0; k < group->nbasis; ++k) {
                station_norm += coef[g][k] * dot(group->gram[k], coef[g], group->nbasis);
            }
            station_cross += peak_correlation(group, coef[g], NULL);
        }
        norm  += station_norm;
        cross += station_cross;
    }

    // 只接受正标量矩解，各深度和机制共用全台网的加权观测能量
    if(norm > 0 && cross > 0) {
        trial->amplitude = cross / norm;
        trial->error     = GRT_MAX(0.0, energy - trial->amplitude * cross) / energy;
    } else {
        trial->amplitude = 0;
        trial->error     = INFINITY;
    }
}

/**
 * 生成单个角度的粗搜或细搜节点，跨界区间先展开为连续区间
 *
 * @param[in]   grid    机制搜索网格
 * @param[in]   range   当前角度的起止值
 * @param[in]   wrap    跨界时回绕的角度，倾角不跨界
 * @param[in]   center  当前角度的细搜中心，粗搜时为 NULL
 * @param[out]  count   节点数
 *
 * @return 按搜索顺序排列的角度节点，由调用方释放
 */
static real_t *angle_nodes(const GCAP_GRID *grid, const real_t range[2], real_t wrap, const real_t *center, int *count)
{
    real_t lo = range[0];
    real_t hi = range[1];
    bool crossesBoundary = (hi < lo);
    if(crossesBoundary) {
        hi += 360;
    }
    bool isFullCircle = (hi - lo == 360);
    real_t step = center ? grid->fine : grid->coarse;
    real_t origin = lo;
    real_t first = 0;
    real_t last  = 0;

    if(!center) {
        // 局部范围包含两端，完整周期只取一次首尾重合的节点
        if(hi > lo) {
            last = ceil((hi - lo) / step - 1e-10);
            if(isFullCircle) {
                --last;
            }
        }
    } else {
        // 细搜以粗搜最优点为锚点，仅完整周期可越过搜索范围的两端
        origin = *center;
        if(crossesBoundary && origin < lo) {
            origin += 360;
        }
        real_t left = origin - lo;
        real_t right = hi - origin;
        if(isFullCircle) {
            left = right = 180;
        }
        first = -floor(GRT_MIN(left, grid->half) / step + 1e-10);
        last  =  floor(GRT_MIN(right, grid->half) / step + 1e-10);
        if(isFullCircle && (last - first) * step >= 360 - 1e-10) {
            --last;
        }
    }

    // 只在分配数组前确认实际节点数能用下标类型表示
    real_t n = last - first + 1;
    *count = (int)llround(n);
    if(*count != n) {
        GRTRaiseError("Too many angle nodes for step %g.", step);
    }
    real_t *nodes = GRT_SAFE_CALLOC(*count, sizeof(*nodes));
    for(int i = 0; i < *count; ++i) {
        real_t x = origin + (first + i) * step;
        if(isFullCircle) {
            x -= 360 * floor((x - lo) / 360);
        } else {
            if(!center && i == *count - 1) {
                x = hi;
            }
            x = GRT_MAX(lo, GRT_MIN(hi, x));
            if(crossesBoundary && x >= wrap) {
                x -= 360;
            }
        }
        nodes[i] = x;
    }
    return nodes;
}

/**
 * 按走向并行搜索，按固定顺序归并各走向的最优解
 *
 * @param[in]   grid      角度搜索参数
 * @param[in]   stations  台站和波形段
 * @param[in]   count     台站数量
 * @param[in]   energy    全台网加权观测能量
 * @param[in]   center    细搜中心，粗搜时为 NULL
 * @param[out]  out       角度节点和误差数组，由调用方释放，传入 NULL 时不保存
 *
 * @return 当前网格的最优解，细搜时包含粗搜中心
 */
static GCAP_SOLUTION search_grid(const GCAP_GRID *grid, const GCAP_STATION *stations, size_t count, real_t energy,
                                 const GCAP_SOLUTION *center, GCAP_ERROR_GRID *out)
{
    const real_t *strike0 = NULL;
    const real_t *dip0    = NULL;
    const real_t *rake0   = NULL;
    if(center) {
        strike0 = &center->mechanism[0];
        dip0    = &center->mechanism[1];
        rake0   = &center->mechanism[2];
    }

    int ns, nd, nr;
    real_t *strike = angle_nodes(grid, grid->strike, 360, strike0, &ns);
    real_t *dip    = angle_nodes(grid, grid->dip,      0, dip0,    &nd);
    real_t *rake   = angle_nodes(grid, grid->rake,   180, rake0,   &nr);
    real_t *error = NULL;
    if(out) {
        error = GRT_SAFE_CALLOC((size_t)ns * nd, nr * sizeof(*error));
        *out = (GCAP_ERROR_GRID){ns, nd, nr, strike, dip, rake, error};
    }

    GCAP_SOLUTION *rows = GRT_SAFE_CALLOC(ns, sizeof(*rows));
    int threads = grt_get_num_threads(ns);
    #pragma omp parallel for num_threads(threads) schedule(static)
    for(int i = 0; i < ns; ++i) {
        rows[i].error = INFINITY;
        GCAP_SOLUTION trial = {0};
        trial.mechanism[0] = strike[i];
        for(int j = 0; j < nd; ++j) {
            trial.mechanism[1] = dip[j];
            for(int k = 0; k < nr; ++k) {
                trial.mechanism[2] = rake[k];
                evaluate(stations, count, energy, &trial);

                // 各线程只写自己的走向切片，无正标量矩解的节点记为缺测
                if(error) {
                    error[((size_t)i * nd + j) * nr + k] = (trial.amplitude > 0) ? trial.error : NAN;
                }
                if(trial.error < rows[i].error) {
                    rows[i] = trial;
                }
            }
        }
    }
    // 细搜误差相同时沿用粗搜解
    GCAP_SOLUTION best = {.error = INFINITY};
    if(center) {
        best = *center;
    }
    for(int i = 0; i < ns; ++i) {
        if(rows[i].error < best.error) {
            best = rows[i];
        }
    }
    free(rows);
    if(!out) {
        free(strike);
        free(dip);
        free(rake);
    }
    return best;
}

GCAP_SOLUTION grt_gcap_search(const GCAP_GRID *grid, const GCAP_STATION *stations, size_t count, real_t energy, GCAP_ERROR_GRID grids[2])
{
    GCAP_SOLUTION best = search_grid(grid, stations, count, energy, NULL, grids ? &grids[0] : NULL);
    if(grid->coarse != grid->fine && best.amplitude > 0) {
        best = search_grid(grid, stations, count, energy, &best, grids ? &grids[1] : NULL);
    }
    return best;
}
