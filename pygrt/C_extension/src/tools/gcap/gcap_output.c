/**
 * @file   gcap_output.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-30
 *
 * 保存分段波形反演的输入文件、观测和合成波形、误差网格及结果表
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

#include "grt/common/checkerror.h"
#include "grt/common/mynetcdf.h"
#include "grt/common/sacio.h"
#include "grt/common/util.h"
#include "gcap.h"

/** 结果表中根据实际内容确定的列宽 */
typedef struct {
    int depth;              ///< 震源深度原文
    int station;            ///< 台站名
    int status;             ///< 波形段拟合状态
    int obs;                ///< 观测波形相对路径
} GCAP_COLUMNS;

/** 反演期间共用一份波形段结果表，配置和台站数组由主程序持有 */
struct GCAP_OUTPUT {
    const GCAP_CONFIG *config;     ///< 反演参数
    const GCAP_STATION *stations;  ///< 台站数组
    size_t count;                  ///< 台站数量
    real_t dt;                     ///< 采样间隔，s
    FILE *fp;                      ///< 波形段结果文件
    GCAP_COLUMNS columns;          ///< 结果表列宽
};

/**
 * 保存未加时移和权重的拟合波形段
 *
 * @param[in]  dir    输出目录
 * @param[in]  sta    当前台站
 * @param[in]  s      拟合波形段
 * @param[in]  dt     采样间隔，s
 * @param[in]  depth  震源深度，km，负值表示观测记录
 * @param[in]  x      待保存的采样序列
 */
static void save_trace(const char *dir, const GCAP_STATION *sta, const GCAP_SEGMENT *s, real_t dt, real_t depth, const real_t *x)
{
    char *path = NULL;
    GRT_SAFE_ASPRINTF(&path, "%s/%s.%s.sac", dir, sta->name, s->info->name);
    SACTRACE *trace = grt_new_SACTRACE(dt, s->n, (depth < 0) ? s->obs_b : s->syn_b);
    trace->hd.dist = sta->dist;
    trace->hd.az   = sta->az;
    if(depth >= 0) {
        trace->hd.evdp = depth;
    }
    snprintf(trace->hd.kstnm, sizeof(trace->hd.kstnm), "%.8s", sta->name);
    snprintf(trace->hd.kcmpnm, sizeof(trace->hd.kcmpnm), "%c", GRT_ZRT_CODES[s->info->component]);
    trace->hd.depmin = trace->hd.depmax = x[0];
    for(int n = 0; n < s->n; ++n) {
        trace->data[n] = x[n];
        trace->hd.depmin = GRT_MIN(trace->hd.depmin, x[n]);
        trace->hd.depmax = GRT_MAX(trace->hd.depmax, x[n]);
    }
    grt_write_SACTRACE(path, trace);
    grt_free_SACTRACE(trace);
    free(path);
}

/**
 * 按实际数据确定列宽，写出物理量、频带和波形段表头
 *
 * @param[in]  fp        波形段结果文件
 * @param[in]  config    模块参数
 * @param[in]  stations  台站数组
 * @param[in]  count     台站数量
 *
 * @return 写入各行时使用的列宽
 */
static GCAP_COLUMNS write_segment_header(FILE *fp, const GCAP_CONFIG *config, const GCAP_STATION *stations, size_t count)
{
    GCAP_COLUMNS col = {.depth = strlen("# depth_km"), .station = strlen("station"), .status = strlen("status")};
    for(size_t h = 0; h < config->ndepth; ++h) {
        col.depth = GRT_MAX(col.depth, (int)strlen(config->s_depths[h]));
    }
    for(size_t i = 0; i < count; ++i) {
        col.station = GRT_MAX(col.station, (int)strlen(stations[i].name));
        for(int j = 0; j < GCAP_NSEG; ++j) {
            col.status = GRT_MAX(col.status, (int)strlen(stations[i].seg[j].status));
        }
    }
    col.obs = col.station + strlen("obs/.Surf.Z.sac");
    fprintf(fp, "# %s", config->isVelocity ? "Velocity (cm/s)" : "Displacement (cm)");
    for(int p = 0; p < 2; ++p) {
        const real_t *band = config->bands[p].band;
        fprintf(fp, "    %s: ", p ? "Surf" : "Pnl");
        if(band[1] > 0) {
            fprintf(fp, "%g-%g Hz", band[0], band[1]);
        } else {
            fputs("unfiltered", fp);
        }
    }
    fputc('\n', fp);
    fprintf(fp, "%-*s  %-*s  %-7s  %-*s  %9s %7s %13s %10s %11s %10s %10s  %6s %6s %9s %7s %11s %11s  %10s %10s %10s %10s  %-*s  %s\n",
            col.depth, "# depth_km", col.station, "station", "segment", col.status, "status", "dist_km", "az_deg", "p_takeoff_deg",
            "weight", "effective", "begin_s", "end_s", "npts", "lag", "shift_s", "cc", "error", "peak",
            "obs_b", "syn_b", "duration_s", "delay_s", col.obs, "obs", "syn");
    return col;
}

/**
 * 写入单个台站的拟合结果，未参与拟合的波形段也保留一行
 *
 * @param[in]  out    各深度共用的输出信息
 * @param[in]  h      当前深度下标
 * @param[in]  dir    当前深度的合成波形输出目录
 * @param[in]  sta    当前台站
 * @param[in]  fits   各段拟合结果
 */
static void save_station(const GCAP_OUTPUT *out, size_t h, const char *dir, const GCAP_STATION *sta, const GCAP_FIT fits[GCAP_NSEG])
{
    FILE *fp = out->fp;
    const GCAP_COLUMNS *col = &out->columns;
    const GCAP_CONFIG *config = out->config;
    real_t dt = out->dt;
    real_t takeoff = sta->queries ? sta->queries[h].takeoff : NAN;
    for(int j = 0; j < GCAP_NSEG; ++j) {
        const GCAP_SEGMENT *s = &sta->seg[j];
        const GCAP_FIT *fit = &fits[j];
        fprintf(fp, "%*s  %-*s  %-7s  %-*s  %9.2f %7.2f %13.2f %10.4g %11.5g %10.3f %10.3f  ",
                col->depth, config->s_depths[h], col->station, sta->name, s->info->name, col->status, s->status,
                sta->dist, sta->az, takeoff, s->weight, s->effective, s->begin, s->end);
        if(!fit->syn) {
            fprintf(fp, "%6d %6s %9s %7s %11s %11s  %10s %10s %10s %10s  %-*s  %s\n",
                    0, "nan", "nan", "nan", "nan", "nan", "nan", "nan", "nan", "nan", col->obs, "-", "-");
            continue;
        }

        int shift = fit->shift;
        real_t duration = (s->n - 1) * dt;
        real_t delay    = s->syn_b - s->obs_b + shift * dt;

        char obs_path[256];
        snprintf(obs_path, sizeof(obs_path), "obs/%s.%s.sac", sta->name, s->info->name);
        fprintf(fp, "%6d %6d %9.3f %7.1f %11.5g %11.4e  %10.3f %10.3f %10.5g %10.5g  %-*s  syn/%s/%s.%s.sac\n",
                s->n, shift, shift * dt, 100 * fit->cc, fit->error, fit->peak, s->obs_b, s->syn_b, duration, delay, col->obs, obs_path,
                grt_get_basename(dir), sta->name, s->info->name);
        save_trace(dir, sta, s, dt, config->depths[h], fit->syn);
    }
}

/**
 * 检查写入状态并关闭结果表
 *
 * @param[in]  fp  结果表文件
 */
static void close_table(FILE *fp)
{
    if(ferror(fp) || fclose(fp) != 0) {
        GRTRaiseError("Failed to write gcap output table.");
    }
}

/**
 * 检查文件名冲突后按原名复制配置和权重文件
 *
 * @param[in]  config       模块参数
 * @param[in]  config_path  命令行指定的配置文件路径
 */
static void save_inputs(const GCAP_CONFIG *config, const char *config_path)
{
    const char *inputs[] = {config_path, config->weight_file};
    const char *names[] = {grt_get_basename(config_path), grt_get_basename(config->weight_file)};
    const char *reserved[] = {"depths.dat", "segments.dat", "obs", "syn", "error"};
    if(!strcasecmp(names[0], names[1])) {
        GRTRaiseError("Configuration and weight files must have distinct names in %s.", config->output_dir);
    }

    char *copies[2] = {NULL};
    for(int i = 0; i < 2; ++i) {
        for(size_t j = 0; j < sizeof(reserved) / sizeof(reserved[0]); ++j) {
            if(!strcasecmp(names[i], reserved[j])) {
                GRTRaiseError("Input file %s conflicts with gcap output %s.", inputs[i], reserved[j]);
            }
        }
        GRT_SAFE_ASPRINTF(&copies[i], "%s/%s", config->output_dir, names[i]);
        if(grt_is_same_file(copies[i], inputs[1 - i])) {
            GRTRaiseError("Cannot copy %s over %s.", inputs[i], inputs[1 - i]);
        }
    }
    if(grt_is_same_file(copies[0], copies[1])) {
        GRTRaiseError("Both input copies point to the same file in %s.", config->output_dir);
    }
    for(int i = 0; i < 2; ++i) {
        grt_copy_file(inputs[i], copies[i]);
        free(copies[i]);
    }
}

GCAP_OUTPUT *grt_gcap_open_output(const GCAP_CONFIG *config, const char *config_path, const GCAP_STATION *stations, size_t count, real_t dt)
{
    const char *root = config->output_dir;
    GRTCheckMakeDir(root);
    save_inputs(config, config_path);
    char *path = NULL;
    GRT_SAFE_ASPRINTF(&path, "%s/obs", root);
    GRTCheckMakeDir(path);
    for(size_t i = 0; i < count; ++i) {
        for(int j = 0; j < GCAP_NSEG; ++j) {
            const GCAP_SEGMENT *s = &stations[i].seg[j];
            if(s->effective > 0) {
                save_trace(path, &stations[i], s, dt, -1, s->obs);
            }
        }
    }

    GRT_SAFE_ASPRINTF(&path, "%s/syn", root);
    GRTCheckMakeDir(path);
    if(config->saveError) {
        GRT_SAFE_ASPRINTF(&path, "%s/error", root);
        GRTCheckMakeDir(path);
    }

    GCAP_OUTPUT *out = GRT_SAFE_CALLOC(1, sizeof(*out));
    out->config   = config;
    out->stations = stations;
    out->count    = count;
    out->dt       = dt;
    GRT_SAFE_ASPRINTF(&path, "%s/segments.dat", root);
    out->fp = GRTCheckOpenFile(path, "w");
    out->columns = write_segment_header(out->fp, config, stations, count);
    free(path);
    return out;
}

void grt_gcap_save_errors(const GCAP_CONFIG *config, size_t h, GCAP_ERROR_GRID grids[2])
{
    char *path = NULL;
    GRT_SAFE_ASPRINTF(&path, "%s/error/depth_%s.nc", config->output_dir, config->s_depths[h]);
    real_t depth = config->depths[h];
    const char *angles[2][3] = {{"cstk", "cdip", "crak"}, {"fstk", "fdip", "frak"}};
    const char *errors[2]    = {"cerr", "ferr"};
    const char *label        = "Weighted residual energy divided by total weighted observed energy";
    int nstage = grids[1].error ? 2 : 1;
    int ncid, coord[2][3], error[2];
    real_t missing = NAN;

    NC_CHECK(nc_create(path, NC_CLOBBER | NC_64BIT_OFFSET, &ncid));
    NC_CHECK(nc_set_fill(ncid, NC_NOFILL, NULL));
    NC_CHECK(NC_FUNC_REAL(nc_put_att)(ncid, NC_GLOBAL, "depth_km", NC_REAL, 1, &depth));
    // 细搜范围随粗搜结果变化，两个阶段分别定义角度维度
    for(int i = 0; i < nstage; ++i) {
        int dims[3];
        int n[] = {grids[i].ns, grids[i].nd, grids[i].nr};
        for(int j = 0; j < 3; ++j) {
            const char *name = angles[i][j];
            NC_CHECK(nc_def_dim(ncid, name, n[j], &dims[j]));
            NC_CHECK(nc_def_var(ncid, name, NC_REAL, 1, &dims[j], &coord[i][j]));
            NC_CHECK(nc_put_att_text(ncid, coord[i][j], "units", strlen("degrees"), "degrees"));
        }
        NC_CHECK(nc_def_var(ncid, errors[i], NC_REAL, 3, dims, &error[i]));
        NC_CHECK(nc_put_att_text(ncid, error[i], "long_name", strlen(label), label));
        NC_CHECK(nc_put_att_text(ncid, error[i], "units", 1, "1"));
        NC_CHECK(NC_FUNC_REAL(nc_put_att)(ncid, error[i], "_FillValue", NC_REAL, 1, &missing));
    }
    NC_CHECK(nc_enddef(ncid));

    for(int i = 0; i < nstage; ++i) {
        NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, coord[i][0], grids[i].strike));
        NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, coord[i][1], grids[i].dip));
        NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, coord[i][2], grids[i].rake));
        NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, error[i], grids[i].error));
    }
    NC_CHECK(nc_close(ncid));
    free(path);

    for(int i = 0; i < nstage; ++i) {
        free(grids[i].strike);
        free(grids[i].dip);
        free(grids[i].rake);
        free(grids[i].error);
    }
}

real_t grt_gcap_fit_and_save(const GCAP_OUTPUT *out, size_t h, const GCAP_SOLUTION *sol, real_t energy)
{
    char *dir = NULL;
    GRT_SAFE_ASPRINTF(&dir, "%s/syn/depth_%s", out->config->output_dir, out->config->s_depths[h]);
    GRTCheckMakeDir(dir);

    real_t error = 0;
    for(size_t i = 0; i < out->count; ++i) {
        const GCAP_STATION *sta = &out->stations[i];
        GCAP_FIT fits[GCAP_NSEG] = {0};
        error += grt_gcap_fit_station(sta, sol, energy, fits);
        save_station(out, h, dir, sta, fits);
        for(int j = 0; j < GCAP_NSEG; ++j) {
            free(fits[j].syn);
        }
    }
    free(dir);
    return error;
}

/**
 * 写出各深度的反演结果并标记最优行，保留无正标量矩解的深度
 *
 * @param[in]  config     模块参数
 * @param[in]  col        结果表列宽
 * @param[in]  solutions  各深度的最优解
 * @param[in]  used       参与拟合的波形段数
 * @param[in]  best       最优深度下标，无解时等于候选深度数
 */
static void save_depths(const GCAP_CONFIG *config, const GCAP_COLUMNS *col, const GCAP_SOLUTION *solutions, int used, size_t best)
{
    char *path = NULL;
    GRT_SAFE_ASPRINTF(&path, "%s/depths.dat", config->output_dir);
    FILE *fp = GRTCheckOpenFile(path, "w");
    fprintf(fp, "%-*s  %8s %7s %8s  %11s %5s  %11s %10s  %5s %4s\n",
            col->depth, "# depth_km", "strike", "dip", "rake", "M0_dyne_cm", "Mw", "error", "VR_percent", "nseg", "best");
    for(size_t h = 0; h < config->ndepth; ++h) {
        const GCAP_SOLUTION *sol = &solutions[h];
        fprintf(fp, "%*s  ", col->depth, config->s_depths[h]);
        if(sol->amplitude == 0) {
            fprintf(fp, "%8s %7s %8s  %11s %5s  %11s %10s  %5d %4d\n", "nan", "nan", "nan", "nan", "nan", "nan", "nan", used, 0);
            continue;
        }
        real_t moment = sol->amplitude * GCAP_MREF;
        real_t mw     = (log10(moment) - 16.1) / 1.5;
        real_t vr     = 100 * (1 - sol->error);
        const real_t *m = sol->mechanism;
        fprintf(fp, "%8.2f %7.2f %8.2f  %11.4e %5.2f  %11.5g %10.2f  %5d %4d\n",
                m[0], m[1], m[2], moment, mw, sol->error, vr, used, h == best);
        if(h == best) {
            GRTRaiseInfo("Best depth %s km, strike/dip/rake %g/%g/%g, M0 %.4e dyne cm, Mw %.2f, VR %.2f%%.",
                         config->s_depths[h], m[0], m[1], m[2], moment, mw, vr);
        }
    }
    close_table(fp);
    free(path);
}

void grt_gcap_close_output(GCAP_OUTPUT *out, const GCAP_SOLUTION *solutions, int used, size_t best)
{
    close_table(out->fp);
    save_depths(out->config, &out->columns, solutions, used, best);
    free(out);
}
