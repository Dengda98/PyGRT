/**
 * @file   secular.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-07
 * 
 *     计算Rayleigh波和Love波的久期函数
 * 
 */

#pragma once 

#include "grt/common/const.h"
#include "grt/common/model.h"
#include "grt/modal/modal_def.h"

/**
 * 为当前频率补建缺失的 GRT 参考层索引，优先选择低于相速度且最接近的层速度对应层位
 * 固体层使用 S 波速度，液体层使用 P 波速度；同速时优先较浅层，无较低速度时取首个适用层
 * 候选层久期函数模小于 rtol 时直接采用，否则回退到久期函数模最小的适用层位
 *
 * @param[in,out]  mstat        已更新角频率的模型状态，累计久期函数计算次数
 * @param[in]      wtype        面波类型
 * @param[in]      rtol         候选层久期函数模的接受阈值
 * @param[in,out]  eigv         当前频率的本征值，已有参考层索引时直接返回
 */
void grt_build_eigenv_iref(MODEL1D_STATE *mstat, DISPER_TYPE wtype, real_t rtol, EIGENV *eigv);

/**
 * 以 iref 层为参考层定义久期函数时，相速度搜索的一个比较合适的起始位置
 *
 * @param[in]     mstat        模型结构体指针
 * @param[in]     iref         当前层位
 * @param[in]     wtype        频散类型
 * @return        相速度搜索起始点
 */
real_t grt_secular_function_cbegin(const MODEL1D_STATE *mstat, const size_t iref, DISPER_TYPE wtype);


#ifdef WITH_BAK
/** 
 * 计算所有层位的两个 P-SV 广义矩阵： RD_RL, RU_FR 
 * 
 * @param[in]      mstat        模型结构体指针
 * @param[in]      k            复数本征波数
 * @param[out]     Mall_RL      所有层的 RD_RL 矩阵
 * @param[out]     Mall_FR      所有层的 RU_FR 矩阵
 */
void grt_GRT_matrix_allLayer_Rayl(MODEL1D_STATE *mstat, const cplx_t k, RT_MATRIX *Mall_RL, RT_MATRIX *Mall_FR);

/** 计算所有层位的两个 SH 广义反射系数 RDL_RL, RUL_FR  */
void grt_GRT_matrix_allLayer_Love(MODEL1D_STATE *mstat, const cplx_t k, RT_MATRIX *Mall_RL, RT_MATRIX *Mall_FR);

/** 
 * 计算指定层位 iref 处的两个 P-SV 广义反射矩阵 RD_RL, RU_FR
 * 
 * @param[in]      mstat        模型结构体指针
 * @param[in]      k            复数本征波数
 * @param[in]      iref         当前层位
 */
void grt_GRT_matrix_Rayl(MODEL1D_STATE *mstat, const cplx_t k, const size_t iref);

/** 计算所有层位的两个 SH 广义矩阵(标量)： RDL_RL, RUL_FR   */
void grt_GRT_matrix_Love(MODEL1D_STATE *mstat, const cplx_t k, const size_t iref);

/**
 * 计算 Rayleigh 波的久期函数
 * 
 * @param[in]      mstat          模型结构体指针
 * @param[in]      cphase         本征相速度
 * @param[in]      iref           当前层位
 * @param[out]     psec           久期函数值
 * @param[out]     wave           参考面下侧的波场振幅，不需要则设置为 NULL
 * @param[out]     other          参考层上侧的波场振幅，有限底界面参考层时改存本层底面振幅，不需要则设置为 NULL
 */
void grt_secular_state_Rayl(
    MODEL1D_STATE *mstat, const real_t cphase, const size_t iref, cplx_t *psec, cplx_t wave[GRT_RAYL_DIM], cplx_t other[GRT_RAYL_DIM]);

/**
 * 计算 Love 波的久期函数
 * 
 * @param[in]      mstat          模型结构体指针
 * @param[in]      cphase         本征相速度
 * @param[in]      iref           当前层位
 * @param[out]     psec           久期函数值
 * @param[out]     wave           对应波场振幅，不需要则设置为NULL
 */
void grt_secular_state_Love(
    MODEL1D_STATE *mstat, real_t cphase, const size_t iref, cplx_t *psec, cplx_t wave[GRT_LOVE_DIM]);

/** 合并 secular_state_Rayl(Love) */
void grt_secular_state(
    MODEL1D_STATE *mstat, real_t cphase, const size_t iref, const DISPER_TYPE wtype, cplx_t *psec, cplx_t *wave, cplx_t *other);
#else
/** 单个模态的回代信息，按模型的物理层编号存放 */
typedef struct {
    RT_MATRIX *layers;       ///< 各层的反射、有效透射和时延，单独求久期函数时为空
    bool mixed;              ///< Rayleigh 波参考面为固液界面
    bool bottom_reference;   ///< Rayleigh 波在最后一个有限层底面匹配
    size_t first;            ///< Love 波连续固体区段的起始层
    size_t end;              ///< Love 波连续固体区段的右开端点
    bool constant;           ///< Love 波常位移模态
} MODAL_PATH;

/**
 * 计算久期函数，可同时恢复参考面振幅并保存回代所需的矩阵
 * @param[in,out]  mstat    模型状态
 * @param[in]      cphase   相速度
 * @param[in]      iref     参考层
 * @param[in]      wtype    面波类型
 * @param[out]     psec     久期函数值
 * @param[out]     wave     参考面下侧振幅，可为空
 * @param[out]     other    固液参考面上侧或有限层底面振幅，可为空
 * @param[in,out]  path     回代信息，layers 由调用方提供 n 行空间，仅求久期函数时传 NULL
 */
void grt_secular_state(MODEL1D_STATE *mstat, real_t cphase, size_t iref, DISPER_TYPE wtype,
                       cplx_t *psec, cplx_t *wave, cplx_t *other, MODAL_PATH *path);
#endif

/** 只求久期函数值，即在 secular_state 中设置 wave=NULL, other=NULL */
void grt_secular_function(
    MODEL1D_STATE *mstat, real_t cphase, const size_t iref, const DISPER_TYPE wtype, cplx_t *psec);

/**
 * 计算分层介质中 Rayleigh 波和 Love 波的 Fast Delta Matrix 久期函数
 *
 * @param[in]      mod1d        分层模型，Love 波传入待计算的连续固体区段
 * @param[in]      omega        实数角频率
 * @param[in]      cphase       相速度，Rayleigh 波须低于各半空间内存在的体波速度
 * @param[in]      wtype        面波类型
 * @return        带符号的实数久期函数值
 */
real_t grt_delta_secular(const MODEL1D *mod1d, real_t omega, real_t cphase, DISPER_TYPE wtype);

/**
 * 计算 Love 波的 Fast Delta Matrix 久期函数，并按需利用同一次递推统计位移节点
 * 根据 Sturm-Liouville 理论，位移节点数给出试探相速度以下的累计零点数
 *
 * @param[in]      mod1d        待计算的连续固体区段
 * @param[in]      omega        角频率
 * @param[in]      cphase       相速度，须低于各半空间的 S 波速度
 * @param[out]     count        给定相速度以下的根数，不需要则传 NULL
 * @return        带符号的实数久期函数值
 */
real_t grt_delta_love_secular(const MODEL1D *mod1d, real_t omega, real_t cphase, size_t *count);

/**
 * 根据 Sturm-Liouville 理论，由 Love 波位移节点数得到试探相速度以下的累计零点数
 *
 * @param[in]      mod1d        待计算的连续固体区段
 * @param[in]      omega        角频率
 * @param[in]      cphase       相速度，须低于各半空间的 S 波速度
 * @return        给定相速度以下的根数
 */
size_t grt_delta_love_count(const MODEL1D *mod1d, real_t omega, real_t cphase);

/**
 * 用 k=0 的 SH 传播解计算有限固体区段的长波极限计数
 *
 * @param[in]      mod1d        两端均为有限边界的固体区段
 * @param[in]      omega        角频率，应避开恰好处于截止频率的位置
 * @return        长波极限的累计零点数
 */
size_t grt_delta_love_count_zero_k(const MODEL1D *mod1d, real_t omega);

/**
 * 取得分层模型中的下一个连续固体区段，返回的模型借用原模型的数组
 *
 * @param[in]      model        原分层模型
 * @param[in,out]  cursor       起始层号，返回区段末端的下一层号
 * @param[out]     section      固体区段和两端的有效 SH 边界条件
 * @return        是否找到固体区段
 */
bool grt_next_love_section(const MODEL1D *model, size_t *cursor, MODEL1D *section);
