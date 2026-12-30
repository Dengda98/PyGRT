/**
 * @file   gcap.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-29
 *
 * 分段波形反演内部数据，时间以发震时刻为零点
 *
 * CAP 方法参考文献
 *
 *   1. Zhao, L. S., and D. V. Helmberger (1994). Source estimation from broadband regional seismograms.
 *      Bulletin of the Seismological Society of America, 84(1), 91-104. https://doi.org/10.1785/BSSA0840010091
 *   2. Zhu, L., and D. V. Helmberger (1996). Advancement in source estimation techniques using broadband regional seismograms.
 *      Bulletin of the Seismological Society of America, 86(5), 1634-1641. https://doi.org/10.1785/BSSA0860051634
 */

#pragma once

#include "grt/common/const.h"
#include "grt/common/search.h"

#define GCAP_NSEG    5        ///< 每个台站的波形段数，Pnl-Z/R 和面波 Z/R/T
#define GCAP_NGROUP  3        ///< 独立搜索时移的组数，Pnl、Rayleigh 和 Love
#define GCAP_NBASIS  3        ///< 双力偶的基本源型数，Z/R 使用 DD、DS、SS，T 只使用 DS、SS
#define GCAP_MREF    1e20     ///< 参考标量矩，dyne cm

/** 每一波型的输入参数 */
typedef struct {
    bool hasAutoWindow;       ///< 是否指定了自动窗偏移
    real_t window[2];         ///< 自动窗起止时间相对 P 或 S 初至的偏移，s
    real_t band[2];           ///< 频带下限和上限，Hz，未设置时均为零
    real_t shift;             ///< 最大绝对时移，s
    real_t amplitude_factor;  ///< 波型的振幅系数
    real_t distance_power;    ///< 振幅距离补偿的指数
} GCAP_BAND;

/** 双力偶机制搜索网格，单位为度 */
typedef struct {
    bool isEnabled;           ///< 是否启用双力偶搜索
    real_t strike[2];         ///< 走向范围，允许跨越 0 度
    real_t dip[2];            ///< 倾角范围
    real_t rake[2];           ///< 滑动角范围，允许跨越 +/-180 度
    real_t coarse;            ///< 粗搜步长
    real_t fine;              ///< 细搜步长
    real_t half;              ///< 细搜半宽
} GCAP_GRID;

/** YAML 配置，所有路径相对于配置文件所在目录解析 */
typedef struct {
    char *output_dir;          ///< 输出目录
    bool saveError;            ///< 是否保存各深度的机制搜索误差网格

    char *obs_dir;             ///< 观测目录
    bool isVelocity;           ///< 观测量是否为速度
    real_t scale;              ///< 换算为 cm 或 cm/s 的倍数
    char *weight_file;         ///< 台站权重文件

    char *grn_dir;             ///< 动态格林函数库根目录
    real_t *depths;            ///< 候选震源深度，km
    char **s_depths;           ///< 输出目录和结果表使用的震源深度原文
    size_t ndepth;             ///< 深度数
    real_t receiver;           ///< 接收深度，km
    GRT_SAMPLE_MODE mode;      ///< 格林函数库查询方式
    char *stf_option;          ///< 供点源合成使用的时间函数选项

    GCAP_BAND bands[2];        ///< Pnl 和面波的拟合参数
    real_t time_taper;         ///< 时间窗两端的过渡比例
    real_t freq_taper[2];      ///< 低频端和高频端的过渡宽度占带宽的比例
    GCAP_GRID dc;              ///< 双力偶搜索配置
} GCAP_CONFIG;

/** 波型决定拟合参数，时移组决定哪些分量一起平移 */
typedef enum { GCAP_PNL, GCAP_SURF } GCAP_PHASE;
typedef enum { GCAP_PNL_ZR, GCAP_SURF_ZR, GCAP_SURF_T } GCAP_GROUP_ID;

/** 权重文件中每个波形段的固定属性 */
typedef struct {
    const char *name;      ///< 波形段名称
    int component;         ///< ZRT 分量下标
    GCAP_PHASE phase;      ///< 拟合窗、频带和距离补偿对应的波型
    GCAP_GROUP_ID group;   ///< 共用时移的组号
} GCAP_SEGMENT_INFO;

/** 单个波形段，全部候选深度共用同一个观测拟合窗 */
typedef struct {
    const GCAP_SEGMENT_INFO *info;   ///< 权重列对应的固定定义
    real_t weight;                   ///< 权重文件原值
    real_t effective;                ///< 平方残差的权重，零表示未参与
    const char *status;              ///< 拟合状态或未参与拟合的原因
    real_t begin;                    ///< 请求的拟合窗起点，s
    real_t end;                      ///< 请求的拟合窗终点，s
    real_t obs_b;                    ///< 观测段实际起点，s
    int n;                           ///< 拟合窗采样点数
    const struct GCAP_FILTER *filter; ///< 同波型、同窗长共享的滤波器，NULL 表示不滤波
    real_t *obs;                     ///< 处理后的观测段
    real_t energy;                   ///< 未加权的观测能量
    real_t syn_b;                    ///< 当前深度合成段实际起点，未加最佳时移，s
    real_t *basis[GCAP_NBASIS];      ///< 当前深度的基函数，按基本源型排列
} GCAP_SEGMENT;

/** 同组分量共用辐射系数和时移，搜索前合并各段的加权内积 */
typedef struct {
    int lag;                                ///< 单侧最大时移，单位为采样点
    int nbasis;                             ///< 基函数个数，整组停用时为零
    real_t gram[GCAP_NBASIS][GCAP_NBASIS];  ///< 加权基函数内积矩阵
    real_t *corr;                           ///< 加权互相关，按时移和基本源型排列
} GCAP_GROUP;

/** 一个台站在指定深度的插值角点和时间参考 */
typedef struct {
    int count;              ///< 参与插值的角点数
    size_t indices[8];      ///< 角点在格林函数库中的下标
    real_t weights[8];      ///< 角点权重
    real_t begin;           ///< 合成记录起点，s
    real_t tp;              ///< 插值参考 P 波初至，s
    real_t takeoff;         ///< P 波初至出射角，度
} GCAP_QUERY;

/** 单个台站的源台几何和拟合波形段 */
typedef struct {
    char name[128];                ///< 权重文件中的台站名
    real_t dist;                   ///< 震中距，km
    real_t az;                     ///< 源到台站的方位角，度
    bool needsComponent[3];        ///< 参与合成的 ZRT 分量
    GCAP_QUERY *queries;           ///< 各深度的插值角点和初至信息，整站停用时为 NULL
    GCAP_SEGMENT seg[GCAP_NSEG];   ///< 各段观测与合成波形
    GCAP_GROUP group[GCAP_NGROUP]; ///< 各时移组的搜索数据
} GCAP_STATION;

/** 指定深度下的双力偶解 */
typedef struct {
    real_t mechanism[GRT_MECHANISM_NUM];  ///< 前三个元素依次为走向、倾角和滑动角，度
    real_t amplitude;                     ///< 最佳 M0 / GCAP_MREF，零表示无正标量矩解
    real_t error;                         ///< 全台网加权残差能量与加权观测能量之比，无正标量矩解时为 INFINITY
} GCAP_SOLUTION;

/** 一个深度下单次粗搜或细搜的实际节点和误差 */
typedef struct {
    int ns;                   ///< 走向节点数
    int nd;                   ///< 倾角节点数
    int nr;                   ///< 滑动角节点数
    real_t *strike;           ///< 走向，度
    real_t *dip;              ///< 倾角，度
    real_t *rake;             ///< 滑动角，度
    real_t *error;            ///< 归一化残差能量，按 [strike][dip][rake] 排列
} GCAP_ERROR_GRID;

/** 最优机制下单个波形段的拟合结果 */
typedef struct {
    real_t *syn;       ///< 未加时移的合成波形，未参与拟合时为 NULL
    int shift;         ///< 最佳时移，单位为采样点
    real_t cc;         ///< 对齐后的相关系数
    real_t error;      ///< 该段对全台网归一化误差的贡献
    real_t peak;       ///< 观测和合成波形的最大绝对振幅
} GCAP_FIT;

/** 各深度共用的输出文件和格式 */
typedef struct GCAP_OUTPUT GCAP_OUTPUT;

/**
 * 从单个 YAML 文档读取并检查反演参数
 *
 * @param[in]   path    配置文件路径
 * @param[out]  config  已初始化为零的反演配置
 */
void grt_gcap_read_config(const char *path, GCAP_CONFIG *config);

/**
 * 按时移组合并当前深度各段的基函数内积和线性互相关
 *
 * @param[in,out]  sta  已截取各段观测和合成基函数的台站
 */
void grt_gcap_prepare_groups(GCAP_STATION *sta);

/**
 * 按当前深度已准备好的内积和互相关进行粗搜，粗细步长不同时再做局部细搜
 *
 * @param[in]   grid      角度搜索参数
 * @param[in]   stations  台站和波形段
 * @param[in]   count     台站数量
 * @param[in]   energy    全台网加权观测能量
 * @param[out]  grids     初始化为零的粗搜和细搜误差网格，传入 NULL 时不保存
 *
 * @return 当前深度下误差最小的双力偶解
 */
GCAP_SOLUTION grt_gcap_search(const GCAP_GRID *grid, const GCAP_STATION *stations, size_t count, real_t energy, GCAP_ERROR_GRID grids[2]);

/**
 * 按最佳时移合成各段波形，直接复算残差，避免近乎完美匹配时能量相减的舍入误差
 *
 * @param[in]   sta     当前台站
 * @param[in]   sol     最优解
 * @param[in]   energy  全台网加权观测能量
 * @param[out]  fits    初始化为零的各段拟合结果，合成波形由调用方释放
 *
 * @return 该台站各段对总误差的贡献之和
 */
real_t grt_gcap_fit_station(const GCAP_STATION *sta, const GCAP_SOLUTION *sol, real_t energy, GCAP_FIT fits[GCAP_NSEG]);

/**
 * 备份输入文件，保存观测波形并打开波形段结果表
 *
 * @param[in]  config       反演参数
 * @param[in]  config_path  命令行指定的配置文件路径
 * @param[in]  stations     台站数组
 * @param[in]  count        台站数量
 * @param[in]  dt           采样间隔，s
 *
 * @return 各深度共用的输出信息，由 grt_gcap_close_output 释放
 */
GCAP_OUTPUT *grt_gcap_open_output(const GCAP_CONFIG *config, const char *config_path, const GCAP_STATION *stations, size_t count, real_t dt);

/**
 * 保存当前深度实际搜索的误差网格，写完释放各网格的节点和误差数组
 *
 * @param[in]      config  反演参数
 * @param[in]      h       当前深度下标
 * @param[in,out]  grids   粗搜和细搜的角度节点及误差
 */
void grt_gcap_save_errors(const GCAP_CONFIG *config, size_t h, GCAP_ERROR_GRID grids[2]);

/**
 * 逐台站复算最优解的拟合结果并写出波形段和合成记录
 *
 * @param[in]  out     各深度共用的输出信息
 * @param[in]  h       当前深度下标
 * @param[in]  sol     当前深度的最优解
 * @param[in]  energy  全台网加权观测能量
 *
 * @return 由各段残差累加得到的归一化误差
 */
real_t grt_gcap_fit_and_save(const GCAP_OUTPUT *out, size_t h, const GCAP_SOLUTION *sol, real_t energy);

/**
 * 关闭波形段结果表，汇总各深度的最优解并释放输出信息
 *
 * @param[in]  out        各深度共用的输出信息
 * @param[in]  solutions  各深度的最优解
 * @param[in]  used       参与拟合的波形段数
 * @param[in]  best       最优深度下标，无解时等于候选深度数
 */
void grt_gcap_close_output(GCAP_OUTPUT *out, const GCAP_SOLUTION *solutions, int used, size_t best);
