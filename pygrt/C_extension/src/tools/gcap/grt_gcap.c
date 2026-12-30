/**
 * @file   grt_gcap.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-29
 *
 * 用分段区域波形和动态格林函数库反演双力偶震源机制及标量矩
 *
 * CAP 方法参考文献
 *
 *   1. Zhao, L. S., and D. V. Helmberger (1994). Source estimation from broadband regional seismograms.
 *      Bulletin of the Seismological Society of America, 84(1), 91-104. https://doi.org/10.1785/BSSA0840010091
 *   2. Zhu, L., and D. V. Helmberger (1996). Advancement in source estimation techniques using broadband regional seismograms.
 *      Bulletin of the Seismological Society of America, 86(5), 1634-1641. https://doi.org/10.1785/BSSA0860051634
 */

#include <float.h>

#include "grt.h"
#include "gcap.h"

/** 模块的反演参数统一从 YAML 配置文件读取 */
typedef GCAP_CONFIG GRT_MODULE_CTRL;

/** 权重列顺序同时决定结果表的输出顺序 */
static const GCAP_SEGMENT_INFO segment_info[GCAP_NSEG] = {
    // 名称     分量  波型       时移组
    {"Pnl.Z",   0,  GCAP_PNL,  GCAP_PNL_ZR },
    {"Pnl.R",   1,  GCAP_PNL,  GCAP_PNL_ZR },
    {"Surf.Z",  0,  GCAP_SURF, GCAP_SURF_ZR},
    {"Surf.R",  1,  GCAP_SURF, GCAP_SURF_ZR},
    {"Surf.T",  2,  GCAP_SURF, GCAP_SURF_T },
};

/** 当前反演的采样间隔固定，每种波型按窗长复用滤波器 */
typedef struct GCAP_FILTER {
    FFTW_HOLDER *fwd;          ///< 正变换计划和工作数组
    FFTW_HOLDER *inv;          ///< 反变换计划和工作数组
    real_t *taper;             ///< 时域过渡系数
    real_t *gain;              ///< 含反变换缩放的频域增益
    struct GCAP_FILTER *next;  ///< 同波型的下一种窗长
} GCAP_FILTER;

/** 准备观测和合成波形时跨台站共享的数据 */
typedef struct {
    int nt;                   ///< 合成记录采样点数
    real_t href;              ///< 自动窗参考深度，km
    MODEL1D *reference;       ///< 自动窗参考模型，按需构建
    GCAP_FILTER *filters[2];  ///< Pnl 和面波的滤波器
} GCAP_PREP;

/**
 * 释放反演配置及其持有的路径和深度数组
 *
 * @param[in]  Ctrl  模块参数
 */
static void free_Ctrl(GRT_MODULE_CTRL *Ctrl)
{
    free(Ctrl->grn_dir);
    free(Ctrl->obs_dir);
    free(Ctrl->weight_file);
    free(Ctrl->output_dir);
    free(Ctrl->depths);
    GRT_SAFE_FREE_PTR_ARRAY(Ctrl->s_depths, Ctrl->ndepth);
    free(Ctrl->stf_option);
    free(Ctrl);
}

/** 打印命令用法和配置模板的导出方式 */
static void print_help(void)
{
grt_print_logo();
printf("\n"
"    Invert regional ZRT waveforms for a double couple and scalar moment.\n"
"\n"
"Usage:\n"
"----------------------------------------------------------------\n"
"    grt gcap config.yaml       Run the inversion.\n"
"    grt gcap -T                Print the annotated YAML template to stdout.\n"
"    grt gcap -h                Display this help.\n"
"\n"
"    Save it with grt gcap -T > config.yaml and see the comments for details.\n\n");
}

/**
 * 处理帮助和模板选项，或从命令行指定的文件读取反演配置
 *
 * @param[out]  Ctrl  模块参数
 * @param[in]   argc  命令行参数个数
 * @param[in]   argv  命令行参数列表
 */
static void getopt_from_command(GRT_MODULE_CTRL *Ctrl, int argc, char **argv)
{
    // -h 打印帮助
    if(argc == 2 && !strcmp(argv[1], "-h")) {
        print_help();
        exit(EXIT_SUCCESS);
    }

    // -T 将编译时嵌入的 YAML 模板原样写入标准输出
    if(argc == 2 && !strcmp(argv[1], "-T")) {
        static const unsigned char gcap_template[] = {
            #include "config.yaml.inc"
        };
        if(fwrite(gcap_template, 1, sizeof(gcap_template), stdout) != sizeof(gcap_template) || fflush(stdout) != 0) {
            GRTRaiseError("Cannot write the gcap configuration template.");
        }
        exit(EXIT_SUCCESS);
    }

    if(argc != 2 || argv[1][0] == '-') {
        GRTRaiseError("Usage: grt gcap config.yaml. Use -T for a template or -h for help.");
    }
    grt_gcap_read_config(argv[1], Ctrl);
}

/**
 * 按实际源台几何查询格林函数库，合成起点沿用 syn 对单点源的约定
 *
 * @param[in]  Ctrl   模块参数
 * @param[in]  lib    动态格林函数库
 * @param[in]  sta    当前台站
 * @param[in]  depth  震源深度，km
 *
 * @return 插值角点、权重和合成时间参考
 */
static GCAP_QUERY query_library(const GRT_MODULE_CTRL *Ctrl, const DYGRNLIB *lib, const GCAP_STATION *sta, real_t depth)
{
    GCAP_QUERY q = {.begin = INFINITY, .tp = SAC_FLOAT_UNDEF, .takeoff = NAN};
    q.count = grt_dygrnlib_find_corners(lib, depth, Ctrl->receiver, sta->dist, Ctrl->mode, q.indices, q.weights);
    if(q.count < 1) {
        GRTRaiseError("%s outside GF library: source=%g receiver=%g DIST=%g km. Ranges: %g/%g, %g/%g, %g/%g.",
                      sta->name, depth, Ctrl->receiver, sta->dist, lib->depsrcs[0], lib->depsrcs[lib->ndepsrc - 1],
                      lib->deprcvs[0], lib->deprcvs[lib->ndeprcv - 1], lib->rs[0], lib->rs[lib->nr - 1]);
    }

    // 合成记录从最早的角点起算，P 波初至在逐深度准备基函数时对齐
    for(int k = 0; k < q.count; ++k) {
        const DYGRNLIB_NODE *node = &lib->nodes[q.indices[k]];
        grt_check_source_medium(GRT_SYN_DC, false, node->vs);
        q.begin = GRT_MIN(q.begin, node->b);
    }
    return q;
}

/**
 * 计算从边界向内的半余弦过渡系数
 *
 * @param[in]  x      到边界的有符号距离，向内为正
 * @param[in]  width  过渡带宽度，与 x 的单位相同
 *
 * @return 边界外为 0，过渡带内从 0 增至 1
 */
static real_t cosine_edge(real_t x, real_t width)
{
    if(x < 0) {
        return 0;
    }
    if(x >= width) {
        return 1;
    }
    return 0.5 * (1 - cos(PI * x / width));
}

/**
 * 查找同波型、同窗长的滤波器，首次使用时建立 FFTW 计划并计算过渡系数
 *
 * @param[in,out]  prep   波形准备数据
 * @param[in]      Ctrl   模块参数
 * @param[in]      phase  波型
 * @param[in]      n      时间窗采样点数
 * @param[in]      dt     采样间隔，s
 *
 * @return 共享滤波器，未指定频带时返回 NULL
 */
static GCAP_FILTER *get_filter(GCAP_PREP *prep, const GRT_MODULE_CTRL *Ctrl, GCAP_PHASE phase, int n, real_t dt)
{
    const real_t *band = Ctrl->bands[phase].band;
    if(band[1] == 0) {
        return NULL;
    }
    for(GCAP_FILTER *f = prep->filters[phase]; f; f = f->next) {
        if(f->fwd->nt == (size_t)n) {
            return f;
        }
    }

    GCAP_FILTER *filter = GRT_SAFE_CALLOC(1, sizeof(*filter));
    filter->next = prep->filters[phase];
    prep->filters[phase] = filter;

    size_t nf = n / 2 + 1;
    real_t df = 1 / (n * dt);
    filter->fwd   = grt_create_fftw_holder_R2C_1D(n, dt, nf, df);
    filter->inv   = grt_create_fftw_holder_C2R_1D(n, dt, nf, df);
    filter->taper = GRT_SAFE_MALLOC(n * sizeof(real_t));
    filter->gain  = GRT_SAFE_MALLOC(nf * sizeof(real_t));

    int taper = (int)rint(Ctrl->time_taper * n);
    for(int i = 0; i < n; ++i) {
        filter->taper[i] = cosine_edge(GRT_MIN(i, n - 1 - i), taper);
    }

    real_t bandwidth  = band[1] - band[0];
    real_t low_width  = Ctrl->freq_taper[0] * bandwidth;
    real_t high_width = Ctrl->freq_taper[1] * bandwidth;
    bool hasPassbandSample = false;
    for(size_t k = 0; k < nf; ++k) {
        real_t f = k * df;
        real_t gain = cosine_edge(f - band[0], low_width) * cosine_edge(band[1] - f, high_width);
        if(gain > 0) {
            hasPassbandSample = true;
        }
        filter->gain[k] = gain / n;
    }
    if(!hasPassbandSample) {
        GRTRaiseError("No frequency samples inside %g/%g Hz for %d samples (df=%g Hz).", band[0], band[1], n, df);
    }
    return filter;
}

/**
 * 观测段和合成基函数使用相同的时间窗和频带，在并行搜索前串行复用工作数组
 *
 * @param[in]   s       拟合波形段
 * @param[in]   x       从拟合窗起点开始的采样序列
 * @param[out]  result  处理后的波形，未指定频带时直接复制
 */
static void process_window(const GCAP_SEGMENT *s, const real_t *x, real_t *result)
{
    const GCAP_FILTER *filter = s->filter;
    if(!filter) {
        memcpy(result, x, s->n * sizeof(real_t));
        return;
    }
    FFTW_HOLDER *fwd = filter->fwd;
    FFTW_HOLDER *inv = filter->inv;
    for(int i = 0; i < s->n; ++i) {
        fwd->w_t[i] = x[i] * filter->taper[i];
    }
    fftw_execute(fwd->plan);
    for(size_t k = 0; k < fwd->nf; ++k) {
        inv->W_f[k] = fwd->W_f[k] * filter->gain[k];
    }
    fftw_execute(inv->plan);
    memcpy(result, inv->w_t, s->n * sizeof(real_t));
}

/**
 * 释放全部波型的滤波器及自动窗参考模型
 *
 * @param[in,out]  prep  波形准备数据
 */
static void free_prep(GCAP_PREP *prep)
{
    for(int p = 0; p < 2; ++p) {
        GCAP_FILTER *filter = prep->filters[p];
        while(filter) {
            GCAP_FILTER *next = filter->next;
            grt_destroy_fftw_holder(filter->fwd);
            grt_destroy_fftw_holder(filter->inv);
            free(filter->taper);
            free(filter->gain);
            free(filter);
            filter = next;
        }
    }
    if(prep->reference) {
        grt_free_mod1d(prep->reference);
    }
}

/**
 * 向下取整采样点数，补偿 SAC 单精度采样间隔在整数边界的舍入误差
 *
 * @param[in]  samples  时间跨度与采样间隔之比
 *
 * @return 补偿后向下取整的采样点数
 */
static real_t sample_floor(real_t samples)
{
    return floor(samples + GRT_MIN(1e-3, FLT_EPSILON * fabs(samples)));
}

/**
 * 检查观测和全部候选深度的合成记录是否覆盖拟合窗，截取并处理观测段
 *
 * @param[in]      Ctrl     模块参数
 * @param[in]      sta      当前台站
 * @param[in,out]  s        待处理的波形段，记录拟合状态、观测序列和权重
 * @param[in]      obs      对应分量的观测记录
 * @param[in,out]  prep     波形准备数据
 * @param[in]      dt       采样间隔，s
 */
static void prepare_window(const GRT_MODULE_CTRL *Ctrl, const GCAP_STATION *sta, GCAP_SEGMENT *s, const SACTRACE *obs,
                           GCAP_PREP *prep, real_t dt)
{
    int nt = prep->nt;
    const GCAP_QUERY *queries = sta->queries;
    const GCAP_BAND *band = &Ctrl->bands[s->info->phase];
    real_t b     = (real_t)obs->hd.b - obs->hd.o;
    real_t first = round((s->begin - b) / dt);
    real_t last  = sample_floor((s->end - b) / dt);
    if(!(s->end > s->begin && last >= first)) {
        s->status = "empty_win";
        GRTRaiseWarning("%s %s: empty fitting window [%g, %g] s.", sta->name, s->info->name, s->begin, s->end);
        return;
    }
    if(first < 0 || last >= obs->hd.npts) {
        s->status = "obs_short";
        GRTRaiseWarning("%s %s: skip window [%g, %g] s, observed range [%g, %g] s.",
                        sta->name, s->info->name, s->begin, s->end, b, b + (obs->hd.npts - 1) * dt);
        return;
    }
    s->obs_b = b + first * dt;
    s->n     = (int)(last - first) + 1;

    // 各深度使用同一组拟合段，任一深度覆盖不足就跳过该段
    for(size_t h = 0; h < Ctrl->ndepth; ++h) {
        real_t start = round((s->obs_b - queries[h].begin) / dt);
        if(start < 0 || start + s->n > nt) {
            s->status = "syn_short";
            GRTRaiseWarning("%s %s: skip at all depths, window [%g, %g] s outside synthetic [%g, %g] s at %g km.",
                            sta->name, s->info->name, s->begin, s->end, queries[h].begin, queries[h].begin + (nt - 1) * dt, Ctrl->depths[h]);
            return;
        }
    }

    // CAP 对观测和合成振幅做相同的距离补偿，等价于对内积乘以补偿系数的平方
    real_t gain = band->amplitude_factor * pow(sta->dist / 100.0, band->distance_power);
    s->effective = s->weight * gain * gain;
    if(s->effective == 0) {
        s->status = "disabled";
        return;
    }
    s->status = "used";

    s->filter = get_filter(prep, Ctrl, s->info->phase, s->n, dt);
    s->obs    = GRT_SAFE_MALLOC(s->n * sizeof(real_t));
    process_window(s, obs->data + (int)first, s->obs);
    for(int i = 0; i < s->n; ++i) {
        s->obs[i] *= Ctrl->scale;
        s->energy += s->obs[i] * s->obs[i];
    }
}

/**
 * 仅读取至少启用一段的分量，核对源台几何和采样间隔
 *
 * @param[in]      Ctrl     模块参数
 * @param[in]      lib      动态格林函数库
 * @param[in,out]  sta      台站及各段权重，返回源台几何
 * @param[out]     obs      各分量的原始记录，由调用方释放
 *
 * @return 是否至少读取了一个分量
 */
static bool read_observations(const GRT_MODULE_CTRL *Ctrl, const DYGRNLIB *lib, GCAP_STATION *sta, SACTRACE *obs[3])
{
    bool hasGeometry = false;
    for(int j = 0; j < GCAP_NSEG; ++j) {
        GCAP_SEGMENT *s = &sta->seg[j];
        int c = s->info->component;
        if(s->weight == 0 || Ctrl->bands[s->info->phase].amplitude_factor == 0) {
            s->status = "disabled";
            continue;
        }
        if(obs[c]) {
            continue;
        }
        char *path = NULL;
        GRT_SAFE_ASPRINTF(&path, "%s/%s/%s.%c.sac", Ctrl->obs_dir, sta->name, sta->name, GRT_ZRT_CODES[c]);
        if(access(path, R_OK)) {
            GRTRaiseError("%s %s: cannot read %s.", sta->name, s->info->name, path);
        }
        obs[c] = grt_read_SACTRACE(path, false);
        const SACHEAD *hd = &obs[c]->hd;
        bool hasSameDelta = (fabs(hd->delta - lib->dt) <= 1e-6 * lib->dt);
        if(hd->iftype != ITIME || hd->leven != 1 || hd->npts < 1 || !hasSameDelta) {
            GRTRaiseError("%s: expected time series with DELTA=%g s.", path, lib->dt);
        }
        if(hd->b == SAC_FLOAT_UNDEF || hd->o == SAC_FLOAT_UNDEF) {
            GRTRaiseError("%s: missing B or O.", path);
        }
        if(!(hd->dist >= 0 && hd->az >= 0 && hd->az <= 360)) {
            GRTRaiseError("%s: invalid DIST or AZ.", path);
        }
        if(hasGeometry && (!GRT_ISCLOSE(sta->dist, hd->dist) || fabs(remainder(sta->az - hd->az, 360)) > 1e-4)) {
            GRTRaiseError("%s: inconsistent DIST or AZ.", path);
        }
        if(!hasGeometry) {
            sta->dist = hd->dist;
            sta->az   = hd->az;
            hasGeometry = true;
        }
        free(path);
    }
    return hasGeometry;
}

/**
 * 查询各深度的格林函数角点，准备观测拟合窗和时移组
 *
 * @param[in]      Ctrl     模块参数
 * @param[in]      lib      动态格林函数库
 * @param[in,out]  sta      当前台站，保存各深度共用的拟合信息
 * @param[in,out]  prep     波形准备数据
 * @param[in]      windows  权重文件中的 Pnl 窗和面波窗，s
 */
static void prepare_station(const GRT_MODULE_CTRL *Ctrl, const DYGRNLIB *lib, GCAP_STATION *sta, GCAP_PREP *prep, const real_t windows[2][2])
{
    SACTRACE *obs[3] = {NULL};
    if(!read_observations(Ctrl, lib, sta, obs)) {
        return;
    }

    // 覆盖范围检查和后续合成共用插值角点
    GCAP_QUERY *ref = NULL;
    sta->queries = GRT_SAFE_CALLOC(Ctrl->ndepth, sizeof(GCAP_QUERY));
    for(size_t h = 0; h < Ctrl->ndepth; ++h) {
        sta->queries[h] = query_library(Ctrl, lib, sta, Ctrl->depths[h]);
        if(Ctrl->depths[h] == prep->href) {
            ref = &sta->queries[h];
        }
    }

    // 两种自动窗均需 S 初至，只有 Pnl 需要 P 初至
    bool automatic[2] = {false};
    for(int j = 0; j < GCAP_NSEG; ++j) {
        const GCAP_SEGMENT *s = &sta->seg[j];
        GCAP_PHASE phase = s->info->phase;
        if(!s->status && windows[phase][0] == 0 && windows[phase][1] == 0) {
            automatic[phase] = true;
        }
    }
    real_t tp = SAC_FLOAT_UNDEF;
    real_t ts = SAC_FLOAT_UNDEF;
    if(automatic[GCAP_PNL] || automatic[GCAP_SURF]) {
        if(!prep->reference) {
            prep->reference = grt_read_mod1d_from_modarr(lib->nlayer, lib->modarr, "gcap", prep->href, Ctrl->receiver, true);
        }
        const MODEL1D *model = prep->reference;
        ts = grt_compute_travt1d(model->Thk, model->Vb, model->n, model->isrc, model->ircv, sta->dist);
        if(automatic[GCAP_PNL]) {
            // 中点深度参与反演时，保留同一条 P 波射线的走时和出射角
            tp = grt_compute_travt1d_with_takeoff(model->Thk, model->Va, model->n, model->isrc, model->ircv, sta->dist, ref ? &ref->takeoff : NULL);
            if(ref) {
                ref->tp = tp;
            }
        }
    }

    for(int j = 0; j < GCAP_NSEG; ++j) {
        GCAP_SEGMENT *s = &sta->seg[j];
        if(s->status != NULL) {
            continue;
        }
        GCAP_PHASE phase = s->info->phase;
        const GCAP_BAND *band = &Ctrl->bands[phase];
        s->begin = windows[phase][0];
        s->end   = windows[phase][1];
        if(automatic[phase]) {
            if(!band->hasAutoWindow) {
                const char *key = (phase == GCAP_PNL) ? "PNL" : "SURF";
                GRTRaiseError("%s %s requires %s.WINDOW or manual times in %s.", sta->name, s->info->name, key, Ctrl->weight_file);
            }
            real_t arrival = (phase == GCAP_PNL) ? tp : ts;
            if(arrival == SAC_FLOAT_UNDEF || ts == SAC_FLOAT_UNDEF) {
                GRTRaiseWarning("%s %s: no theoretical arrival, skipping segment.", sta->name, s->info->name);
                s->status = "no_arrival";
                continue;
            }
            s->begin = arrival + band->window[0];
            s->end   = arrival + band->window[1];
            if(phase == GCAP_PNL) {
                s->end = GRT_MIN(s->end, ts);
            }
        }
        prepare_window(Ctrl, sta, s, obs[s->info->component], prep, lib->dt);
        if(s->effective == 0) {
            continue;
        }

        // 同组各段共用时移范围，基函数和相关数组在各深度间反复填充
        sta->needsComponent[s->info->component] = true;
        GCAP_GROUP *group = &sta->group[s->info->group];
        if(!group->nbasis) {
            group->nbasis = (s->info->group == GCAP_SURF_T) ? 2 : GCAP_NBASIS;
            group->lag = (int)GRT_MIN(sample_floor(band->shift / lib->dt), prep->nt);
            group->corr = GRT_SAFE_MALLOC((size_t)(2 * group->lag + 1) * group->nbasis * sizeof(real_t));
        }
        for(int k = 0; k < group->nbasis; ++k) {
            s->basis[k] = GRT_SAFE_MALLOC(s->n * sizeof(real_t));
        }
    }
    if(!sta->needsComponent[0] && !sta->needsComponent[1] && !sta->needsComponent[2]) {
        GRT_SAFE_FREE_PTR(sta->queries);
    }
    for(int c = 0; c < 3; ++c) {
        grt_free_SACTRACE(obs[c]);
    }
}

/**
 * 读取十列权重文件并准备各台站的观测段
 *
 * @param[in]      Ctrl    模块参数
 * @param[in]      lib     动态格林函数库
 * @param[in,out]  prep    波形准备数据
 * @param[in,out]  count   台站数，初值为 0
 * @param[in,out]  energy  全台网加权观测能量，初值为 0
 * @param[in,out]  used    参与拟合的波形段数，初值为 0
 *
 * @return 台站数组，数组及各段观测序列由调用方释放
 */
static GCAP_STATION *read_stations(const GRT_MODULE_CTRL *Ctrl, const DYGRNLIB *lib, GCAP_PREP *prep, size_t *count, real_t *energy, int *used)
{
    FILE *fp = GRTCheckOpenFile(Ctrl->weight_file, "r");
    GCAP_STATION *stations = NULL;
    char *line = NULL;
    size_t capacity = 0;
    size_t lineno = 0;
    while(grt_getline(&line, &capacity, fp) >= 0) {
        ++lineno;
        if(grt_is_comment_or_empty_line(line)) {
            continue;
        }
        GCAP_STATION sta = {0};
        real_t weights[GCAP_NSEG], windows[2][2];
        char extra;
        int n = sscanf(line, "%127s %lf %lf %lf %lf %lf %lf %lf %lf %lf %c", sta.name,
                       &weights[0], &weights[1], &weights[2], &weights[3], &weights[4],
                       &windows[0][0], &windows[0][1], &windows[1][0], &windows[1][1], &extra);
        if(n != 10 || !strcmp(sta.name, ".") || !strcmp(sta.name, "..") ||
           strspn(sta.name, "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ._-") != strlen(sta.name)) {
            GRTRaiseError("%s:%zu: expected station, five weights and four times.", Ctrl->weight_file, lineno);
        }
        for(size_t i = 0; i < *count; ++i) {
            if(!strcmp(stations[i].name, sta.name)) {
                GRTRaiseError("%s:%zu: duplicate station %s.", Ctrl->weight_file, lineno, sta.name);
            }
        }
        for(int p = 0; p < 2; ++p) {
            real_t b = windows[p][0];
            real_t e = windows[p][1];
            if((b != 0 || e != 0) && b >= e) {
                GRTRaiseError("%s:%zu: invalid window.", Ctrl->weight_file, lineno);
            }
        }

        for(int j = 0; j < GCAP_NSEG; ++j) {
            if(weights[j] < 0) {
                GRTRaiseError("%s:%zu: invalid weight.", Ctrl->weight_file, lineno);
            }
            sta.seg[j] = (GCAP_SEGMENT){.info = &segment_info[j], .weight = weights[j]};
        }

        prepare_station(Ctrl, lib, &sta, prep, windows);
        for(int j = 0; j < GCAP_NSEG; ++j) {
            if(sta.seg[j].effective != 0) {
                *energy += sta.seg[j].effective * sta.seg[j].energy;
                ++*used;
            }
        }
        stations = GRT_SAFE_REALLOC(stations, (*count + 1) * sizeof(*stations));
        stations[(*count)++] = sta;
    }
    if(ferror(fp)) {
        GRTRaiseError("Cannot read %s.", Ctrl->weight_file);
    }
    free(line);
    fclose(fp);
    if(!isfinite(*energy) || *energy <= 0) {
        GRTRaiseError("No usable segments with positive finite observed energy.");
    }
    return stations;
}

/**
 * 每个台站只合成一次完整的基本波形，再分波型处理
 *
 * @param[in]      Ctrl   模块参数
 * @param[in]      lib    动态格林函数库
 * @param[in]      fault  提供基本源型掩码和矩率函数的点源
 * @param[in]      nt     合成记录采样点数
 * @param[in,out]  sta    当前台站，返回各段基函数、内积和互相关
 * @param[in]      h      当前深度下标
 * @param[in]      model  当前深度下各台站共用的分层模型
 */
static void prepare_basis(const GRT_MODULE_CTRL *Ctrl, const DYGRNLIB *lib, const FINITE_FAULT *fault, int nt,
                          GCAP_STATION *sta, size_t h, const MODEL1D *model)
{
    if(!sta->queries) {
        return;
    }

    // 一次射线计算同时取得插值所需的 P 波初至和结果表中的出射角
    GCAP_QUERY *q = &sta->queries[h];
    if(q->tp == SAC_FLOAT_UNDEF) {
        q->tp = grt_compute_travt1d_with_takeoff(model->Thk, model->Va, model->n, model->isrc, model->ircv, sta->dist, &q->takeoff);
    }
    if(q->count > 1 && q->tp == SAC_FLOAT_UNDEF) {
        GRTRaiseError("No P arrival for interpolation at %s, depth %g.", sta->name, Ctrl->depths[h]);
    }

    // 逐角点叠加所需的基本源型，暂不乘震源机制的辐射系数
    prealChnlGrid traces = {{NULL}};
    real_t *work = GRT_SAFE_MALLOC(nt * sizeof(*work));
    for(int k = 0; k < q->count; ++k) {
        const DYGRNLIB_NODE *node = &lib->nodes[q->indices[k]];
        long long shift = grt_dygrnlib_shift(lib, node, q->begin, q->tp, q->count, fault->stf_delay);
        DYGRNLIB_WAVEFORMS *corner = grt_dygrnlib_read_node(lib, q->indices[k], fault);
        GRT_LOOP_ChnlGrid(im, c) {
            if(!sta->needsComponent[c] || !fault->required_gf_sources[im]) {
                continue;
            }
            if(!traces[im][c]) {
                traces[im][c] = GRT_SAFE_CALLOC(nt, sizeof(real_t));
            }
            grt_dygrnlib_convolve(lib, fault, corner->gf[0][im][c], nt, shift, q->weights[k], work, traces[im][c]);
        }
        grt_dygrnlib_free_waveforms(corner);
    }
    free(work);

    // 先对整条记录做物理量转换，再分别截取各波型的时间窗
    if(!Ctrl->isVelocity) {
        GRT_LOOP_ChnlGrid(im, c) {
            if(traces[im][c]) {
                grt_trap_integral(traces[im][c], nt, lib->dt);
            }
        }
    }
    for(int j = 0; j < GCAP_NSEG; ++j) {
        GCAP_SEGMENT *s = &sta->seg[j];
        if(s->effective == 0) {
            continue;
        }
        int start = (int)llround((s->obs_b - q->begin) / lib->dt);
        s->syn_b = q->begin + start * lib->dt;
        const GCAP_GROUP *group = &sta->group[s->info->group];
        int first = (s->info->group == GCAP_SURF_T) ? GRT_SRC_M_DS_INDEX : GRT_SRC_M_DD_INDEX;
        for(int k = 0; k < group->nbasis; ++k) {
            const real_t *trace = traces[first + k][s->info->component];
            process_window(s, trace + start, s->basis[k]);
        }
    }
    GRT_LOOP_ChnlGrid(im, c) {
        free(traces[im][c]);
    }
    grt_gcap_prepare_groups(sta);
}

/**
 * 同一深度的所有台站共用插入虚拟层后的模型，参考深度可复用自动窗模型
 *
 * @param[in]      Ctrl      模块参数
 * @param[in]      lib       动态格林函数库
 * @param[in]      fault     提供基本源型掩码和矩率函数的点源
 * @param[in]      prep      观测窗和基函数共用的准备数据
 * @param[in]      h         当前深度下标
 * @param[in,out]  stations  台站数组，返回当前深度的基函数和分组内积
 * @param[in]      count     台站数量
 */
static void prepare_depth(const GRT_MODULE_CTRL *Ctrl, const DYGRNLIB *lib, const FINITE_FAULT *fault, const GCAP_PREP *prep,
                          size_t h, GCAP_STATION *stations, size_t count)
{
    real_t depth = Ctrl->depths[h];
    MODEL1D *model = (depth == prep->href) ? prep->reference : NULL;
    if(!model) {
        model = grt_read_mod1d_from_modarr(lib->nlayer, lib->modarr, "gcap", depth, Ctrl->receiver, true);
    }
    for(size_t i = 0; i < count; ++i) {
        prepare_basis(Ctrl, lib, fault, prep->nt, &stations[i], h, model);
    }
    if(model != prep->reference) {
        grt_free_mod1d(model);
    }
}

/**
 * 释放各台站的波形段、分组互相关和格林函数查询结果
 *
 * @param[in]  stations  台站数组
 * @param[in]  count     台站数量
 */
static void free_stations(GCAP_STATION *stations, size_t count)
{
    for(size_t i = 0; i < count; ++i) {
        for(int j = 0; j < GCAP_NSEG; ++j) {
            free(stations[i].seg[j].obs);
            for(int k = 0; k < GCAP_NBASIS; ++k) {
                free(stations[i].seg[j].basis[k]);
            }
        }
        for(int g = 0; g < GCAP_NGROUP; ++g) {
            free(stations[i].group[g].corr);
        }
        free(stations[i].queries);
    }
    free(stations);
}

/** 逐深度反演双力偶震源机制和标量矩 */
int gcap_main(int argc, char **argv)
{
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));
    getopt_from_command(Ctrl, argc, argv);

    DYGRNLIB *lib = grt_dygrnlib_load(Ctrl->grn_dir, false);
    if(lib->direct_node_input) {
        GRTRaiseError("GRN_DIR must point to a library root.");
    }
    for(int p = 0; p < 2; ++p) {
        if(Ctrl->bands[p].band[1] >= 0.5 / lib->dt) {
            GRTRaiseError("%s.BAND: upper frequency must be below Nyquist (%g Hz).", p ? "SURF" : "PNL", 0.5 / lib->dt);
        }
    }

    // 仅用点源对象准备基本源型掩码和统一阻尼的矩率函数
    real_t dt = lib->dt;
    real_t mechanism[GRT_MECHANISM_NUM] = {0};
    FINITE_FAULT *fault = grt_finite_fault_from_point(Ctrl->depths[0], GRT_SYN_DC, GCAP_MREF, false, mechanism, dt, lib->stf_decay, Ctrl->stf_option);
    int nt = grt_syn_output_npts(lib->nt, dt, 1, fault);

    // 全部候选深度共用观测段和归一化误差的分母
    size_t count = 0;
    int used = 0;
    real_t energy = 0;
    GCAP_PREP prep = {.nt = nt, .href = 0.5 * (Ctrl->depths[0] + Ctrl->depths[Ctrl->ndepth - 1])};
    GCAP_STATION *stations = read_stations(Ctrl, lib, &prep, &count, &energy, &used);

    GCAP_OUTPUT *out = grt_gcap_open_output(Ctrl, argv[1], stations, count, dt);

    // 逐深度准备合成基函数、搜索机制并保存最优解
    GCAP_SOLUTION *solutions = GRT_SAFE_CALLOC(Ctrl->ndepth, sizeof(*solutions));
    size_t best = Ctrl->ndepth;
    for(size_t h = 0; h < Ctrl->ndepth; ++h) {
        GRTRaiseInfo("Depth %s km (%zu/%zu), %d active segments.", Ctrl->s_depths[h], h + 1, Ctrl->ndepth, used);

        prepare_depth(Ctrl, lib, fault, &prep, h, stations, count);
        GCAP_ERROR_GRID grids[2] = {0};
        GCAP_SOLUTION sol = grt_gcap_search(&Ctrl->dc, stations, count, energy, Ctrl->saveError ? grids : NULL);
        if(Ctrl->saveError) {
            grt_gcap_save_errors(Ctrl, h, grids);
        }

        // 用最优机制逐段复算残差，再比较不同深度的误差
        if(sol.amplitude > 0) {
            sol.error = grt_gcap_fit_and_save(out, h, &sol, energy);
            if(best == Ctrl->ndepth || sol.error < solutions[best].error) {
                best = h;
            }
        } else {
            GRTRaiseWarning("No positive moment solution at %g km.", Ctrl->depths[h]);
        }
        solutions[h] = sol;
    }
    grt_gcap_close_output(out, solutions, used, best);
    if(best == Ctrl->ndepth) {
        GRTRaiseError("No positive moment solution at any depth.");
    }

    free_stations(stations, count);
    free_prep(&prep);
    grt_finite_fault_free(1, fault);
    grt_dygrnlib_free(lib);
    free(solutions);
    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}
