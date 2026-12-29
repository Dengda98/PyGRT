/**
 * @file   model.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * `MODEL1D` 结构体相关操作函数
 */

#pragma once

#include <complex.h>
#include <stdbool.h>
#include "grt/common/const.h"
#include "grt/common/RT_matrix.h"


/** 1D 模型结构体，包括多个水平层，以及复数形式的弹性参数 */
typedef struct {
    size_t n;  ///< 层数，注意包括了震源和接收点的虚拟层，(n>=3)
    real_t depsrc;     ///< 震源深度 km
    real_t deprcv;     ///< 接收点深度 km
    real_t depgap;     ///< 震源与接收点的深度差绝对值 km
    size_t isrc; ///< 震源所在虚拟层位, isrc>=1
    size_t ircv; ///< 接收点所在虚拟层位, ircv>=1, ircv != isrc
    bool ircvup; ///< 接收点位于浅层, ircv < isrc
    bool io_depth; ///< 读取的模型首列为每层顶界面深度
    bool srcrcv_isInserted;  ///< 震源和台站是否已经以虚拟层的形式插入
    cplx_t omgref;   ///< 参考圆频率, 用于计算衰减

    real_t *Thk; ///< Thk[n], 最后一层厚度不使用(当作正无穷), km
    real_t *Dep; ///< Dep[n], 每一层顶界面深度，第一层必须为 0.0
    real_t *Va;  ///< Va[n]   P波速度  km/s
    real_t *Vb;  ///< Vb[n]   S波速度  km/s
    real_t *Rho; ///< Rho[n]  密度  g/cm^3
    real_t *Qa; ///< Qa[n]     P波Q值
    real_t *Qb; ///< Qb[n]     S波Q值
    real_t *Qainv; ///<   1/Q_p
    real_t *Qbinv; ///<   1/Q_s
    bool   *isLiquid;   ///< 每层是否为液体层

    GRT_BOUND_TYPE topbound;  ///< 顶界面的边界条件
    GRT_BOUND_TYPE botbound;  ///< 底界面的边界条件

    char *modelname; ///< 模型名称，不含路径，由结构体拥有
    size_t nmodarr;  ///< 原始模型层数（未插入震源/台站虚拟层）
    real_t (*modarr)[GRT_MODARR_NCOL];  ///< 原始模型矩阵，每行 Thk/Va/Vb/Rho/Qa/Qb
    bool hasLiquid;    ///< 是否含有液体层
    bool isOcean;      ///< 顶部为连续液体层，下方全部为固体层
    real_t minV;       ///< 所有 P 波和 S 波速度中的最小非零值，单位 km/s
    real_t maxV;       ///< 所有 P 波和 S 波速度中的最大值，单位 km/s
} MODEL1D;


/** 动态传播所需的波型，P-SV 和 SH 共用固体 S 波垂向根 */
typedef enum { GRT_WAVE_PSV, GRT_WAVE_SH, GRT_WAVE_ALL } GRT_WAVE_TYPE;

/** 传播方向沿 z 轴向下为正，上行取 -1，下行取 +1 */
typedef enum { WAVE_UP = -1, WAVE_DOWN = 1 } WAVE_DIR;

/** 单层的介质和传播参数，层厚和密度等原始参数仍由 MODEL1D 保存 */
typedef struct {
    /* 频率更新 */
    cplx_t atna;      ///< P 波衰减因子
    cplx_t atnb;      ///< S 波衰减因子
    cplx_t mu;        ///< 剪切模量
    cplx_t lambda;    ///< 第一拉梅参数
    cplx_t delta;     ///< (lambda+mu)/(lambda+3*mu)
    cplx_t sa2;       ///< P 波慢度平方
    cplx_t sb2;       ///< S 波慢度平方，液体中置零
    cplx_t xi2;       ///< 固体复速度比的平方 xi2 = (Vs/Vp)^2，液体中置零
    cplx_t ka2;       ///< P 波波数平方，ka2 = omega^2*sa2
    cplx_t kb2;       ///< S 波波数平方，kb2 = omega^2*sb2
    cplx_t pressure;  ///< 液体单位声学势的正应力，pressure = -rho*omega^2，固体中置零

    /* 水平波数更新 */
    cplx_t eta;       ///< P 波垂向慢度，a = omega*eta
    cplx_t etb;       ///< S 波垂向慢度，固体中 b = omega*etb，液体中取 p
    cplx_t a;         ///< P 波垂向衰减系数
    cplx_t b;         ///< S 波垂向衰减系数
    cplx_t chi;       ///< 固体 chi = (a-b)/kb2 = (1-xi2)/(a+b)
    cplx_t d;         ///< d = a - b = kb2*chi
    cplx_t G;         ///< G = (k^2-a*b)/kb2 = xi2 + a*chi = 1 - b*chi
    cplx_t H;         ///< H = 2*G-1 = xi2 + d*chi，阻抗和 DS 震源共用
    cplx_t za;        ///< 固体上行阻抗 Z11 = mu*a/G
    cplx_t zb;        ///< 固体上行阻抗 Z22 = mu*b/G
    cplx_t zc;        ///< 固体上下行阻抗 Z12 = Z21 = mu*k*H/G
} MODEL1D_LAYER_STATE;


typedef struct {
    MODEL1D *mod1d;                ///< 共用的原始模型
    MODEL1D_LAYER_STATE *layers;    ///< 当前状态独立持有的 n 个单层参数

    cplx_t omega;     ///< 圆频率
    cplx_t k;         ///< 水平波数
    cplx_t c_phase;   ///< 相速度 omega/k，k=0 时无定义，置零占位
    cplx_t p;         ///< 水平慢度 k/omega
    cplx_t p2;        ///< 水平慢度平方

    /* 根据震源和台站划分的广义 R/T 系数 */
    RT_MATRIX M_AL;
    RT_MATRIX M_BL;
    RT_MATRIX M_RS;
    RT_MATRIX M_FA;
    RT_MATRIX M_FB;
    RT_MATRIX M_top;
    RT_MATRIX M_bot;

    /* 接收点处的接收矩阵 (转为位移u和位移导数uiz的(B_m, C_m, P_m)系分量) */
    cplx_t R_EV[2][2];
    cplx_t R_EVL;
    cplx_t uiz_R_EV[2][2];
    cplx_t uiz_R_EVL;

    size_t neval;    ///< 当前状态下核函数或频散函数的求值次数

} MODEL1D_STATE;

/**
 * 初始化 `MODEL1D` 内存空间 
 * 
 * @param[in]    n        模型层数 
 * @param[in]    modelname 模型名称，不含路径
 * @return    `MODEL1D` 结构体指针
 * 
 */
MODEL1D * grt_init_mod1d(size_t n, const char *modelname);

/**
 * 设置震源和接收点的深度，并更新深度差及相对上下位置
 *
 * 虚拟层和层位索引由调用方按需处理
 *
 * @param[in,out]   mod1d    模型结构体指针
 * @param[in]       depsrc   震源深度 km
 * @param[in]       deprcv   接收点深度 km
 */
void grt_set_mod1d_depths(MODEL1D *mod1d, real_t depsrc, real_t deprcv);

/**
 * 复制 `MODEL1D` 结构体
 * 
 * @param[in]     mod1d1    `MODEL1D` 源结构体指针
 * @return        复制好的 `MODEL1D` 结构体指针
 * 
 */
MODEL1D * grt_copy_mod1d(const MODEL1D *mod1d1);

/**
 * 扩容 `MODEL1D` 结构体
 * 
 * @param[in,out]     mod1d     `MODEL1D` 结构体指针
 * @param[in]         n         新层数
 */
void grt_realloc_mod1d(MODEL1D *mod1d, size_t n);


/**
 * 释放 `MODEL1D` 结构体指针 
 * 
 * @param[out]     mod1d      `MODEL1D` 结构体指针
 */
void grt_free_mod1d(MODEL1D *mod1d);


/**
 * 检查模型中显式给出的品质因子，液体不传播 S 波，允许 Qs 为零
 *
 * @param[in]    vb    S 波速度
 * @param[in]    qa    P 波品质因子
 * @param[in]    qb    S 波品质因子
 * @return       两列品质因子是否有效
 */
static inline bool grt_valid_model_q(real_t vb, real_t qa, real_t qb)
{
    return qa > 0.0 && (qb > 0.0 || (vb == 0.0 && qb == 0.0));
}


/**
 * 从文件中读取模型文件
 * 
 * @param[in]    modelpath      模型文件路径
 * @param[in]    depsrc         震源深度
 * @param[in]    deprcv         接收深度
 * @param[in]    allowLiquid    是否允许液体层
 * @param[in]    warnIfQ        读到 Q 列时是否告警，不决定后续是否使用 Q
 * @return    `MODEL1D` 结构体指针
 * 
 */
MODEL1D * grt_read_mod1d_from_file(
    const char *modelpath, real_t depsrc, real_t deprcv,
    bool allowLiquid, bool warnIfQ);

/**
 * 从模型文件读取 ``nlayer × 6`` 矩阵（Thk, Va, Vb, Rho, Qa, Qb）
 * 若首列以层顶深度给出则先转为厚度；末层厚度保持文件原值
 * 
 * @param[in]     modelpath      模型文件路径
 * @param[out]    nlayer         层数
 * @param[in]     allowLiquid    是否允许液体层（Vs==0）
 * @param[in]     warnIfQ        读到 Q 列时是否告警，不决定后续是否使用 Q
 * @return        新分配的矩阵，调用方负责 free
 */
real_t (* grt_read_modarr_from_file(
    const char *modelpath, size_t *nlayer,
    bool allowLiquid, bool warnIfQ))[GRT_MODARR_NCOL];

/**
 * 由 ``nlayer × 6`` 模型矩阵构建 `MODEL1D`
 * 不修改传入的 ``modarr``，并拷贝一份到 ``MODEL1D.modarr``
 * 
 * @param[in]    nlayer         层数
 * @param[in]    modarr         模型矩阵，每行 Thk/Va/Vb/Rho/Qa/Qb
 * @param[in]    modelname      模型名称，不含路径
 * @param[in]    depsrc         震源深度
 * @param[in]    deprcv         接收深度
 * @param[in]    allowLiquid    是否允许液体层
 * @return    `MODEL1D` 结构体指针
 */
MODEL1D * grt_read_mod1d_from_modarr(
    size_t nlayer, const real_t (*modarr)[GRT_MODARR_NCOL],
    const char *modelname, real_t depsrc, real_t deprcv, bool allowLiquid);

/**
 * 将 ``nlayer × 6`` 模型矩阵写出为文本模型文件
 * 使用 ``%g`` 格式去掉末尾 0，缺少有效品质因子时只写四列
 * 
 * @param[in]    filepath    输出路径
 * @param[in]    nlayer      层数
 * @param[in]    modarr      模型矩阵，每行 Thk/Va/Vb/Rho/Qa/Qb
 */
void grt_write_modarr_to_file(
    const char *filepath, size_t nlayer, const real_t (*modarr)[GRT_MODARR_NCOL]);

/**
 * 由 ``nlayer × 6`` 模型矩阵按深度查层介质
 * 末层视为半空间；恰落在层界面时取上层
 * 
 * @param[in]     nlayer    层数
 * @param[in]     modarr    模型矩阵，每行 Thk/Va/Vb/Rho/Qa/Qb
 * @param[in]     depth     深度 (km)，须 >= 0
 * @param[out]    va        P 波速 (km/s)，可为 NULL
 * @param[out]    vb        S 波速 (km/s)，可为 NULL
 * @param[out]    rho       密度 (g/cm^3)，可为 NULL
 */
void grt_modarr_medium_at_depth(
    size_t nlayer, const real_t (*modarr)[GRT_MODARR_NCOL],
    real_t depth, real_t *va, real_t *vb, real_t *rho);

/**
 * 设置模型的边界条件，并对底界面做检查
 * 
 * @param[in,out]       mod1d      `MODEL1D` 结构体指针
 * @param[in]           topbound   顶层边界条件
 * @param[in]           botbound   底层边界条件
 */
void grt_set_mod1d_boundary(MODEL1D *mod1d, GRT_BOUND_TYPE topbound, GRT_BOUND_TYPE botbound);


/** 台站是否位于固体的刚性边界上，液体的刚性边界仅约束法向位移 */
static inline bool grt_is_rigid_receiver(const MODEL1D *mod1d)
{
    if(mod1d->isLiquid[mod1d->ircv])  return false;

    return (mod1d->topbound == GRT_BOUND_RIGID && GRT_SAME_DEPTH(mod1d->deprcv, 0.0)) ||
           (mod1d->botbound == GRT_BOUND_RIGID && GRT_SAME_DEPTH(mod1d->deprcv, mod1d->Dep[mod1d->n-1]));
}


// =====================================================================================================================
// =====================================================================================================================


/**
 * 初始化 `MODEL1D_STATE` 内存空间 
 * 
 * @param[in]     mod1d     `MODEL1D` 结构体指针
 * @return    `MODEL1D_STATE` 结构体指针
 */
MODEL1D_STATE * grt_init_mod1d_state(MODEL1D *mod1d);


/**
 * 复制 `MODEL1D_STATE` 结构体，但其中 mod1d 指针不变
 * 
 * @param[in]     mstat1     `MODEL1D_STATE` 结构体指针
 * @return    `MODEL1D_STATE` 结构体指针
 */
MODEL1D_STATE * grt_copy_mod1d_state(const MODEL1D_STATE *mstat1);


/**
 * 根据给定频率，设置衰减后的弹性参数；若omega实部小于0则视为弹性介质
 * 
 * @param[in,out]     mstat      `MODEL1D_STATE` 结构体指针
 * @param[in]         omega      圆频率
 * @param[in]         isElastic  是否为忽略层内的Q值
 * 
 */
void grt_update_mod1d_state_omega(MODEL1D_STATE *mstat, const cplx_t omega, const bool isElastic);

/**
 * 根据非零圆频率和水平波数更新层内传播参数
 * 仅求 SH 时跳过 P 波根和 P-SV 阻抗，切换波型后需重新更新
 *
 * @param[in,out] mstat  已更新频率的模型状态
 * @param[in]     k      复数水平波数
 * @param[in]     waves  需要计算的波型
 */
void grt_update_mod1d_state_k(MODEL1D_STATE *mstat, cplx_t k, GRT_WAVE_TYPE waves);


/**
 * 释放 `MODEL1D_STATE` 结构体指针 
 * 
 * @param[out]     mstat      `MODEL1D_STATE` 结构体指针
 */
void grt_free_mod1d_state(MODEL1D_STATE *mstat);


// =====================================================================================================================
// =====================================================================================================================


/**
 * 打印 MODEL1D 模型参数信息，主要用于调试程序 
 * 
 * @param[in]    mod1d    `MODEL1D` 结构体指针
 * 
 */
void grt_print_mod1d(const MODEL1D *mod);


/**
 * 浮点数比较，检查模型中是否存在该速度（不论Vp,Vs）
 * 
 * @param[in]   mod1d    模型
 * @param[in]   vel      输入速度
 * @param[in]   tol      浮点数比较精度
 * @return    是否存在
 */
bool grt_check_vel_in_mod(const MODEL1D *mod1d, const real_t vel, const real_t tol);

/**
 * 计算最大最小速度（非零值）
 * 
 * @param[in]     mod1d   `MODEL1D` 结构体指针
 * @param[out]    vmin    最小速度
 * @param[out]    vmax    最大速度
 * 
 */
void grt_get_mod1d_vmin_vmax(const MODEL1D *mod1d, real_t *vmin, real_t *vmax);
