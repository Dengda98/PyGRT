/**
 * @file   gcap_config.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-30
 *
 * 读取分段波形反演的 YAML 配置
 */

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <yaml.h>

#include "grt/common/checkerror.h"
#include "grt/common/const.h"
#include "grt/common/util.h"
#include "grt/dynamic/signals.h"
#include "gcap.h"

/** 当前 YAML 参数组及其键的读取状态 */
typedef struct {
    const char *path;           ///< 配置文件路径
    yaml_document_t *doc;       ///< 全部分组共用的 YAML 文档
    char *prefix;               ///< 报错时使用的完整分组路径
    yaml_node_pair_t *pairs;    ///< 当前映射的键值对
    size_t count;               ///< 键值对数量
    bool *isKeyRead;            ///< 标记已读取的键，用来检查拼写错误
} GCAP_YAML;

/**
 * 读取标量文本，空字符串须显式加引号
 *
 * @param[in]  node  待解析节点
 * @param[in]  key   报错时使用的参数名
 *
 * @return 由 YAML 文档持有的标量文本
 */
static const char *scalar(const yaml_node_t *node, const char *key)
{
    if(node->type != YAML_SCALAR_NODE || strlen((char *)node->data.scalar.value) != node->data.scalar.length) {
        GRTRaiseError("%s: expected a scalar.", key);
    }
    if(!node->data.scalar.length && node->data.scalar.style == YAML_PLAIN_SCALAR_STYLE) {
        GRTRaiseError("%s: missing value.", key);
    }
    return (const char *)node->data.scalar.value;
}

/**
 * 为当前参数组建立独立的键读取记录
 *
 * @param[in,out]  yaml  已设置文档和组名前缀的解析上下文
 * @param[in]      node  当前组的映射节点
 */
static void init_mapping(GCAP_YAML *yaml, yaml_node_t *node)
{
    if(!node || node->type != YAML_MAPPING_NODE) {
        GRTRaiseError("%s: expected a YAML mapping at %s", yaml->path, *yaml->prefix ? yaml->prefix : "the root.");
    }
    yaml->pairs     = node->data.mapping.pairs.start;
    yaml->count     = node->data.mapping.pairs.top - yaml->pairs;
    yaml->isKeyRead = GRT_SAFE_CALLOC(yaml->count, sizeof(bool));
}

/**
 * 检查未识别的键并释放当前组的读取记录
 *
 * @param[in,out]  yaml  已完成读取的参数组
 */
static void close_mapping(GCAP_YAML *yaml)
{
    for(size_t i = 0; i < yaml->count; ++i) {
        if(!yaml->isKeyRead[i]) {
            yaml_node_t *name = yaml_document_get_node(yaml->doc, yaml->pairs[i].key);
            GRTRaiseError("%s:%zu: unknown key %s%s.", yaml->path, name->start_mark.line + 1, yaml->prefix, scalar(name, "Configuration key"));
        }
    }
    free(yaml->isKeyRead);
    free(yaml->prefix);
}

/**
 * 查找必填参数并标记为已读，参数在组内只能出现一次
 *
 * @param[in,out]  yaml  当前参数组
 * @param[in]      key   参数名
 *
 * @return 参数值对应的 YAML 节点
 */
static yaml_node_t *required(GCAP_YAML *yaml, const char *key)
{
    yaml_node_t *value = NULL;
    for(size_t i = 0; i < yaml->count; ++i) {
        yaml_node_t *name = yaml_document_get_node(yaml->doc, yaml->pairs[i].key);
        if(strcmp(scalar(name, "Configuration key"), key)) {
            continue;
        }
        if(value) {
            GRTRaiseError("%s:%zu: duplicate key %s%s.", yaml->path, name->start_mark.line + 1, yaml->prefix, key);
        }
        value = yaml_document_get_node(yaml->doc, yaml->pairs[i].value);
        yaml->isKeyRead[i] = true;
    }
    if(!value) {
        GRTRaiseError("%s: missing key %s%s.", yaml->path, yaml->prefix, key);
    }
    return value;
}

/**
 * 打开子组，保留完整的组名前缀供报错使用
 *
 * @param[in,out]  parent  父组
 * @param[in]      key     子组名
 *
 * @return 子组解析上下文，读取完毕后调用 close_mapping
 */
static GCAP_YAML open_group(GCAP_YAML *parent, const char *key)
{
    GCAP_YAML group = {.path = parent->path, .doc = parent->doc};
    GRT_SAFE_ASPRINTF(&group.prefix, "%s%s.", parent->prefix, key);
    init_mapping(&group, required(parent, key));
    return group;
}

/**
 * 以配置文件所在目录为起点解析相对路径
 *
 * @param[in]  yaml   当前参数组
 * @param[in]  key    路径参数名
 * @param[in]  value  原始路径
 *
 * @return 解析后的路径，由调用方释放
 */
static char *resolve_path(const GCAP_YAML *yaml, const char *key, const char *value)
{
    if(!*value) {
        GRTRaiseError("%s%s: expected a nonempty path.", yaml->prefix, key);
    }
    bool isAbsolute = (value[0] == '/');
#ifdef _WIN32
    isAbsolute = isAbsolute || value[0] == '\\' || value[1] == ':';
#endif
    char *path = NULL;
    int prefix = isAbsolute ? 0 : (int)(grt_get_basename(yaml->path) - yaml->path);
    GRT_SAFE_ASPRINTF(&path, "%.*s%s", prefix, yaml->path, value);
    return path;
}

/**
 * 读取必填的标量参数
 *
 * @param[in,out]  yaml  当前参数组
 * @param[in]      key   参数名
 *
 * @return 由 YAML 文档持有的标量文本
 */
static const char *read_text(GCAP_YAML *yaml, const char *key)
{
    return scalar(required(yaml, key), key);
}

/**
 * 读取必填的输入输出路径
 *
 * @param[in,out]  yaml  当前参数组
 * @param[in]      key   路径参数名
 *
 * @return 解析后的路径，由调用方释放
 */
static char *read_path(GCAP_YAML *yaml, const char *key)
{
    return resolve_path(yaml, key, read_text(yaml, key));
}

/**
 * 读取布尔开关，只接受不加引号的 true 和 false
 *
 * @param[in,out]  yaml  当前参数组
 * @param[in]      key   开关名
 *
 * @return 开关是否启用
 */
static bool read_bool(GCAP_YAML *yaml, const char *key)
{
    yaml_node_t *node = required(yaml, key);
    const char *value = scalar(node, key);
    if(node->data.scalar.style != YAML_PLAIN_SCALAR_STYLE || (strcmp(value, "true") && strcmp(value, "false"))) {
        GRTRaiseError("%s%s: expected true or false without quotes.", yaml->prefix, key);
    }
    return !strcmp(value, "true");
}

/**
 * 将标量或数组元素的完整文本转换为实数
 *
 * @param[in]  text  待转换文本
 * @param[in]  key   报错时使用的参数名
 *
 * @return 转换后的数值
 */
static real_t parse_number(const char *text, const char *key)
{
    char *end = NULL;
    errno = 0;
    real_t value = strtod(text, &end);
    if(errno || end == text || *end || !isfinite(value)) {
        GRTRaiseError("%s: invalid number '%s'.", key, text);
    }
    return value;
}

/**
 * 读取非负数值
 *
 * @param[in,out]  yaml  当前参数组
 * @param[in]      key   参数名
 *
 * @return 参数值
 */
static real_t read_nonnegative(GCAP_YAML *yaml, const char *key)
{
    real_t value = parse_number(read_text(yaml, key), key);
    if(value < 0) {
        GRTRaiseError("%s%s: expected a nonnegative value.", yaml->prefix, key);
    }
    return value;
}

/**
 * 检查节点是否为序列并取得长度
 *
 * @param[in]  node  待检查节点
 * @param[in]  key   报错时使用的参数名
 *
 * @return 序列元素个数
 */
static size_t sequence_length(const yaml_node_t *node, const char *key)
{
    if(node->type != YAML_SEQUENCE_NODE) {
        GRTRaiseError("%s: expected a YAML sequence.", key);
    }
    return node->data.sequence.items.top - node->data.sequence.items.start;
}

/**
 * 读取成对的数值参数
 *
 * @param[in,out]  yaml        当前参数组
 * @param[in]      key         参数名
 * @param[out]     pair        两个数值，空序列时保持原值
 * @param[in]      allowEmpty  是否允许用 [] 停用参数
 *
 * @return 非空序列返回 true，空序列返回 false
 */
static bool read_pair(GCAP_YAML *yaml, const char *key, real_t pair[2], bool allowEmpty)
{
    char name[64];
    snprintf(name, sizeof(name), "%s%s", yaml->prefix, key);
    yaml_node_t *node = required(yaml, key);
    size_t n = sequence_length(node, name);
    if(allowEmpty && !n) {
        return false;
    }
    if(n != 2) {
        GRTRaiseError("%s: expected two values%s.", name, allowEmpty ? " or []" : "");
    }
    for(size_t i = 0; i < n; ++i) {
        yaml_node_t *item = yaml_document_get_node(yaml->doc, node->data.sequence.items.start[i]);
        pair[i] = parse_number(scalar(item, name), name);
    }
    return true;
}

/**
 * 逐项读取离散震源深度，原文用于命名，数值用于计算
 *
 * @param[in,out]  yaml    合成波形参数组
 * @param[in,out]  config  保存深度数、数值和原文的反演配置
 */
static void read_depths(GCAP_YAML *yaml, GCAP_CONFIG *config)
{
    const char *key = "SOURCE_DEPTHS";
    yaml_node_t *node = required(yaml, key);
    config->ndepth = sequence_length(node, key);
    if(!config->ndepth) {
        GRTRaiseError("%s: expected at least one depth.", key);
    }

    config->depths   = GRT_SAFE_CALLOC(config->ndepth, sizeof(real_t));
    config->s_depths = GRT_SAFE_CALLOC(config->ndepth, sizeof(char *));
    for(size_t i = 0; i < config->ndepth; ++i) {
        yaml_node_t *item = yaml_document_get_node(yaml->doc, node->data.sequence.items.start[i]);
        const char *text = scalar(item, key);
        text += strspn(text, " \t\r\n\v\f");
        config->depths[i] = parse_number(text, key);
        if(config->depths[i] < 0 || (i > 0 && config->depths[i] <= config->depths[i - 1])) {
            GRTRaiseError("%s: depths must be nonnegative and strictly increasing.", key);
        }
        config->s_depths[i] = strdup(text);
    }
}

/**
 * 复用 syn 的 -D 语法，相对于配置文件解析自定义时间函数路径
 *
 * @param[in,out]  yaml    合成波形参数组
 * @param[in,out]  config  保存时间函数选项的反演配置
 */
static void read_stf(GCAP_YAML *yaml, GCAP_CONFIG *config)
{
    const char *stf = read_text(yaml, "STF");
    if(!*stf || *stf == '-') {
        GRTRaiseError("STF: provide the argument of grt syn -D, e.g. \"t/1/1/1\".");
    }
    if(stf[0] == GRT_SIG_CUSTOM && stf[1] == '/') {
        char *path = resolve_path(yaml, "STF", stf + 2);
        GRT_SAFE_ASPRINTF(&config->stf_option, "-D0/%s", path);
        free(path);
        return;
    }
    GRT_SAFE_ASPRINTF(&config->stf_option, "-D%s", stf);
}

/**
 * 读取指定波型的拟合参数
 *
 * @param[in,out]  root    顶层参数组
 * @param[in]      phase   波型对应的组名
 * @param[out]     params  当前波型的时间窗、频带、时移和权重参数
 */
static void read_band(GCAP_YAML *root, const char *phase, GCAP_BAND *params)
{
    GCAP_YAML yaml = open_group(root, phase);
    params->hasAutoWindow = read_pair(&yaml, "WINDOW", params->window, true);
    if(params->hasAutoWindow && params->window[0] >= params->window[1]) {
        GRTRaiseError("%s.WINDOW: expected start < end.", phase);
    }
    params->shift = read_nonnegative(&yaml, "SHIFT");

    bool hasBand = read_pair(&yaml, "BAND", params->band, true);
    if(hasBand && (params->band[0] <= 0 || params->band[0] >= params->band[1])) {
        GRTRaiseError("%s.BAND: expected 0 < low < high.", phase);
    }

    real_t weight[2];
    read_pair(&yaml, "WEIGHT", weight, false);
    if(weight[0] < 0) {
        GRTRaiseError("%s.WEIGHT: expected a nonnegative amplitude factor.", phase);
    }
    params->amplitude_factor = weight[0];
    params->distance_power   = weight[1];
    close_mapping(&yaml);
}

/**
 * 检查角度搜索区间的两个端点，允许周期角度跨界
 *
 * @param[in,out]  yaml   双力偶参数组
 * @param[in]      key    角度参数名
 * @param[out]     range  搜索起止角度，度
 * @param[in]      low    允许的最小角度，度
 * @param[in]      high   允许的最大角度，度
 */
static void read_angle_range(GCAP_YAML *yaml, const char *key, real_t range[2], real_t low, real_t high)
{
    read_pair(yaml, key, range, false);
    if(range[0] < low || range[0] > high || range[1] < low || range[1] > high) {
        GRTRaiseError("%s%s: bounds must be in [%g, %g].", yaml->prefix, key, low, high);
    }
}

/**
 * 读取双力偶搜索网格，走向和滑动角允许跨界，倾角必须递增或固定
 *
 * @param[in,out]  root  顶层参数组
 * @param[out]     grid  双力偶搜索参数
 */
static void read_double_couple(GCAP_YAML *root, GCAP_GRID *grid)
{
    GCAP_YAML yaml = open_group(root, "DOUBLE_COUPLE");
    grid->isEnabled = read_bool(&yaml, "ENABLED");

    read_angle_range(&yaml, "STRIKE", grid->strike,    0, 360);
    read_angle_range(&yaml, "DIP",    grid->dip,       0,  90);
    read_angle_range(&yaml, "RAKE",   grid->rake,   -180, 180);
    if(grid->dip[0] > grid->dip[1]) {
        GRTRaiseError("DOUBLE_COUPLE.DIP: expected lower bound <= upper bound.");
    }

    grid->coarse = read_nonnegative(&yaml, "COARSE_STEP");
    grid->fine   = read_nonnegative(&yaml, "FINE_STEP");
    grid->half   = read_nonnegative(&yaml, "FINE_HALF_WIDTH");
    close_mapping(&yaml);

    if(grid->coarse == 0 || grid->coarse > 360 || grid->fine == 0) {
        GRTRaiseError("Expected 0 < COARSE_STEP <= 360 and FINE_STEP > 0.");
    }
    if(grid->coarse != grid->fine && grid->half == 0) {
        GRTRaiseError("FINE_HALF_WIDTH must be positive for refinement.");
    }
}

/**
 * 读取观测波形的存放位置、物理量、单位换算和台站权重文件路径
 *
 * @param[in,out]  root    顶层参数组
 * @param[in,out]  config  保存观测参数的反演配置
 */
static void read_observed(GCAP_YAML *root, GCAP_CONFIG *config)
{
    GCAP_YAML yaml = open_group(root, "OBSERVED");
    config->obs_dir = read_path(&yaml, "OBS_DIR");
    const char *quantity = read_text(&yaml, "QUANTITY");
    if(strcmp(quantity, "velocity") && strcmp(quantity, "displacement")) {
        GRTRaiseError("%sQUANTITY: expected velocity or displacement.", yaml.prefix);
    }
    config->isVelocity = !strcmp(quantity, "velocity");
    config->scale      = read_nonnegative(&yaml, "SCALE");
    if(config->scale == 0) {
        GRTRaiseError("%sSCALE must be positive.", yaml.prefix);
    }
    config->weight_file = read_path(&yaml, "WEIGHT_FILE");
    close_mapping(&yaml);
}

/**
 * 读取格林函数库采样和合成波形所需的震源参数
 *
 * @param[in,out]  root    顶层参数组
 * @param[in,out]  config  保存合成参数的反演配置
 */
static void read_synthetic(GCAP_YAML *root, GCAP_CONFIG *config)
{
    GCAP_YAML yaml = open_group(root, "SYNTHETIC");
    config->grn_dir = read_path(&yaml, "GRN_DIR");
    read_depths(&yaml, config);
    config->receiver = read_nonnegative(&yaml, "RECEIVER_DEPTH");
    config->mode     = read_bool(&yaml, "INTERPOLATE") ? GRT_SAMPLE_LINEAR : GRT_SAMPLE_NEAREST;
    read_stf(&yaml, config);
    close_mapping(&yaml);
}

void grt_gcap_read_config(const char *path, GCAP_CONFIG *config)
{
    yaml_document_t doc;
    FILE *fp = GRTCheckOpenFile(path, "rb");
    yaml_parser_t parser;
    if(!yaml_parser_initialize(&parser)) {
        GRTRaiseError("Cannot initialize the YAML parser.");
    }
    yaml_parser_set_input_file(&parser, fp);
    if(!yaml_parser_load(&parser, &doc)) {
        GRTRaiseError("%s:%zu:%zu: %s.", path, parser.problem_mark.line + 1, parser.problem_mark.column + 1, parser.problem);
    }

    // 第一个文档后只允许出现流结束标记
    yaml_document_t next;
    if(!yaml_parser_load(&parser, &next) || yaml_document_get_root_node(&next)) {
        GRTRaiseError("%s: expected a single YAML document.", path);
    }
    yaml_document_delete(&next);
    yaml_parser_delete(&parser);
    fclose(fp);

    GCAP_YAML root = {.path = path, .doc = &doc, .prefix = strdup("")};
    init_mapping(&root, yaml_document_get_root_node(&doc));

    // 输入输出
    read_observed(&root, config);
    read_synthetic(&root, config);
    config->output_dir = read_path(&root, "OUTPUT_DIR");
    config->saveError  = read_bool(&root, "SAVE_ERROR");

    // 波形拟合
    read_band(&root, "PNL",  &config->bands[0]);
    read_band(&root, "SURF", &config->bands[1]);
    config->time_taper = read_nonnegative(&root, "TIME_TAPER");
    if(config->time_taper > 0.5) {
        GRTRaiseError("TIME_TAPER: expected a fraction in [0, 0.5].");
    }
    read_pair(&root, "FREQ_TAPER", config->freq_taper, false);
    for(int i = 0; i < 2; ++i) {
        if(config->freq_taper[i] < 0 || config->freq_taper[i] > 0.5) {
            GRTRaiseError("FREQ_TAPER: the %s-frequency fraction must be in [0, 0.5].", i ? "high" : "low");
        }
    }

    // 机制搜索
    read_double_couple(&root, &config->dc);
    close_mapping(&root);
    yaml_document_delete(&doc);

    if(!config->dc.isEnabled) {
        GRTRaiseError("No mechanism search enabled. Set DOUBLE_COUPLE.ENABLED to true.");
    }
}
