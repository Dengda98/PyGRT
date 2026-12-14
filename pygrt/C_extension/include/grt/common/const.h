/**
 * @file   const.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 *                   
 */

#pragma once

#include <stdbool.h> 
#include <complex.h> 
#include <tgmath.h>
#include <omp.h>
#include <stdlib.h>

#include "grt/common/checkerror.h"

// CMPLX macro not exist on MacOS
#ifndef CMPLX
    #define CMPLX(real, imag) ((double)(real) + (double)(imag) * I)  ///< 复数扩展宏，添加此指令以适配MacOS
#endif


#if defined(_WIN32) || defined(__WIN32__)
    #define _TEST_WHETHER_WIN32_ 1
#else
    #define _TEST_WHETHER_WIN32_ 0  ///< 测试是否是windows系统
#endif

#if _TEST_WHETHER_WIN32_
    #include <direct.h> /* _mkdir */
    #define mkdir(x, y) _mkdir(x)  ///< 为windows系统修改mkdir函数
#endif

#define GRT_MAIN_COMMAND   "grt"   ///< 主程序名

// 使用双精度
typedef double real_t;
typedef double complex cplx_t;
#define NC_REAL  NC_DOUBLE
#define NC_FUNC_REAL(func)  func##_double
#define NC_FUNC_INT(func)  func##_int


// 常数
#define RTWOTHIRD 0.6666666666666667  ///< 2/3
#define PI  3.141592653589793        ///< \f$ \pi \f$
#define PI2 6.283185307179586        ///< \f$ 2\pi \f$
#define HALFPI 1.5707963267948966   ///< \f$ \frac{\pi}{2} \f$
#define QUARTERPI 0.7853981633974483   ///< \f$ \frac{\pi}{4} \f$
#define THREEQUARTERPI 2.356194490192345  ///< \f$ \frac{3\pi}{4} \f$
#define FIVEQUARTERPI  3.9269908169872414  ///< \f$ \frac{5\pi}{4} \f$
#define SEVENQUARTERPI  5.497787143782138   ///< \f$ \frac{7\pi}{4} \f$
#define INV_SQRT_TWO 0.7071067811865475   ///< \f$ \frac{1}{\sqrt{2}} \f$ 
#define DEG1 0.017453292519943295  ///< \f$ \frac{\pi}{180} \f$ 
#define GOLDEN_RATIO 0.6180339887498949  ///< \f$ \frac{\sqrt{5}-1}{2} \f$

#define GRT_MIN_DEPTH_GAP_SRC_RCV  0.1  ///< 震源和台站的最小深度差（不做绝对限制，仅用于 kmax_ref 中 hs 的下限）
#define GCC_ALWAYS_INLINE __attribute__((always_inline))  ///< gcc编译器不改动内联函数

#define GRT_SWAP(type, a, b) { type temp = a; a = b; b = temp; } ///< 交换两个变量的值
#define GRT_ZERO_DISTANCE   1e-8   ///< 判定为零震中距的阈值 (km)
#define GRT_SAME_DEPTH(z1, z2)  (fabs((z1) - (z2)) <= GRT_ZERO_DISTANCE)   ///< 判断两个深度是否相同 (km)
#define GRT_IS_ZERO(r)  ((r) <= GRT_ZERO_DISTANCE)   ///< 判断震中距是否为零（或数值上视为零）

#define GRT_STRING_FMT "%18s"  ///< 字符串输出格式
#define GRT_REAL_FMT "%18.8e"  ///< 浮点数输出格式
#define GRT_CMPLX_FMT "%18.8e%16.8e"   ///< 复数输出格式
#define GRT_STR_CMPLX_FMT "%34s"    ///< 与复数格式同长度的字符串输出格式
#define GRT_STRING_LONG_FMT "%25s"  ///< 字符串输出格式（更长）
#define GRT_REAL_LONG_FMT "%25.16e"  ///< 浮点数输出格式（更长）
#define GRT_CMPLX_LONG_FMT "%25.16e %25.16e"   ///< 复数输出格式（更长）
#define GRT_STR_CMPLX_LONG_FMT "%51s"    ///< 与复数格式同长度的字符串输出格式（更长）
#define GRT_CMPLX_SPLIT(x)  creal(x), cimag(x)   ///< 用于打印复数时将实部虚部分开

#define GRT_COMMENT_HEAD  '#'   ///< # 号， 作为注释的字符

#define GRT_NUM_STR "0123456789"   ///< 包括所有数字的字符串宏

#define GRT_MAX(a, b) ((a) > (b) ? (a) : (b))  ///< 求两者较大值
#define GRT_MIN(a, b) ((a) < (b) ? (a) : (b))  ///< 求两者较小值

#define GRT_ISCLOSE(a, b) (fabs((a) - (b)) < GRT_MAX(1e-5, 1e-6 * fabs(a)))  ///< 比较两个浮点数是否接近，以 a 的大小确定容差

#define GRT_SQUARE(x) ((x) * (x))  ///< 计算一个数的平方

// 内存管理
#define GRT_SAFE_MALLOC(size) ({ \
    size_t grt_size_ = (size); \
    void *grt_ptr_ = malloc(grt_size_); \
    if(grt_ptr_ == NULL && grt_size_ != 0){ \
        GRTRaiseError("malloc failed."); \
    } \
    grt_ptr_; \
})

#define GRT_SAFE_CALLOC(nmemb, size) ({ \
    size_t grt_nmemb_ = (nmemb); \
    size_t grt_size_ = (size); \
    void *grt_ptr_ = calloc(grt_nmemb_, grt_size_); \
    if(grt_ptr_ == NULL && grt_nmemb_ != 0 && \
       grt_size_ != 0){ \
        GRTRaiseError("calloc failed."); \
    } \
    grt_ptr_; \
})

#define GRT_SAFE_REALLOC(ptr, size) ({ \
    size_t grt_size_ = (size); \
    void *grt_ptr_ = realloc((ptr), grt_size_); \
    if(grt_ptr_ == NULL && grt_size_ != 0){ \
        GRTRaiseError("realloc failed."); \
    } \
    grt_ptr_; \
})

// 释放单个指针
#define GRT_SAFE_FREE_PTR(ptr) ({\
    if(ptr!=NULL) {\
        free(ptr);\
        ptr=NULL;\
    }\
})

// 释放指针数组
#define GRT_SAFE_FREE_PTR_ARRAY(ptr, count) ({\
    if(ptr!=NULL){\
        for(size_t i=0; i<count; ++i){\
            GRT_SAFE_FREE_PTR((ptr)[i]);\
            (ptr)[i] = NULL;\
        }\
        GRT_SAFE_FREE_PTR(ptr);\
        ptr=NULL;\
    }\
})

#define GRT_SAFE_ASPRINTF(ptr, fmt, ...) ({\
    char *_tmp = NULL;\
    int res;\
    if((res = asprintf(&_tmp, fmt, ##__VA_ARGS__)) == -1){\
        GRTRaiseError("Abnormal Error in function ‘asprintf’.\n");\
    };\
    GRT_SAFE_FREE_PTR(*(ptr));\
    *(ptr) = _tmp; \
})

// -----------------------------------------------------------------------------
#define GRT_RAYL_DIM   4     ///< 矩阵传播中与 Rayleigh 波相关的维度
#define GRT_LOVE_DIM   2     ///< 矩阵传播中与 Love 波相关的项的维度

#define GRT_EGYINTS_MAX    4    ///< 能量积分最大数量
#define GRT_SNSTVTY_MAX    3    ///< 敏感核类型最大数量（alpha, beta, rho）

#define GRT_CHANNEL_NUM    3     ///< 3, 代码中分量个数（ZRT，ZNE），也是核函数类型个数(q, w, v)

#define GRT_INTEG_NUM   4    ///< 4, 代码中积分类型个数
#define GRT_MORDER_MAX   2    ///< 2, 代码中阶数m的最大值
#define GRT_SRC_M_NUM    6   ///< 6, 代码中不同震源、不同阶数的个数
#define GRT_MECHANISM_NUM   6   ///<  6, 描述震源机制的最多参数
#define GRT_MODARR_NCOL  6   ///< 6, 模型矩阵列数：Thk, Va, Vb, Rho, Qa, Qb

#define GRT_PTAM_PT_MAX   36         ///< 36， 最后统计波峰波谷的目标数量
#define GRT_PTAM_WINDOW_SIZE  3      ///< 3，  使用连续点数判断是否为波峰或波谷

#define GRT_INVERSE_SUCCESS   0      ///< 求逆或除法没有遇到除0错误
#define GRT_INVERSE_FAILURE   -1     ///< 求逆或除法遇到除0错误

#define GRT_GTYPES_MAX   2      ///< 2, 所有震源根据是否使用格林函数导数分为两类

#define GRT_MIN_NK  500    ///< 波数积分最少采样点数；nk 不足时收紧 dk

typedef cplx_t     cplxChnlGrid[GRT_SRC_M_NUM][GRT_CHANNEL_NUM];
typedef cplx_t*   pcplxChnlGrid[GRT_SRC_M_NUM][GRT_CHANNEL_NUM];
typedef real_t     realChnlGrid[GRT_SRC_M_NUM][GRT_CHANNEL_NUM];
typedef real_t*   prealChnlGrid[GRT_SRC_M_NUM][GRT_CHANNEL_NUM];
typedef int         intChnlGrid[GRT_SRC_M_NUM][GRT_CHANNEL_NUM];

typedef cplx_t cplxIntegGrid[GRT_SRC_M_NUM][GRT_INTEG_NUM];
typedef real_t realIntegGrid[GRT_SRC_M_NUM][GRT_INTEG_NUM];
typedef size_t sizeIntegGrid[GRT_SRC_M_NUM][GRT_INTEG_NUM];

// 为以上静态多维数组的循环创建宏，谨慎使用，留意作用域
#define GRT_LOOP_ChnlGrid(im, c) \
    for(int im = 0; im < GRT_SRC_M_NUM; ++im) \
        for(int c = 0; c < GRT_CHANNEL_NUM; ++c)

#define GRT_LOOP_IntegGrid(im, v) \
    for(int im = 0; im < GRT_SRC_M_NUM; ++im) \
        for(int v = 0; v < GRT_INTEG_NUM; ++v)

/** 边界条件 */
typedef enum {
    GRT_BOUND_FREE = 0, 
    GRT_BOUND_RIGID,
    GRT_BOUND_HALFSPACE,
} GRT_BOUND_TYPE;

/** 不同震源类型在大小为 GRT_SRC_M_NUM 的数组中的索引 */
enum {
    GRT_SRC_M_EX_INDEX = 0,
    GRT_SRC_M_VF_INDEX = 1,
    GRT_SRC_M_HF_INDEX = 2,
    GRT_SRC_M_DD_INDEX = 3,
    GRT_SRC_M_DS_INDEX = 4,
    GRT_SRC_M_SS_INDEX = 5,
};

// 判断这个索引是不是一个单力源索引
#define GRT_SRC_M_INDEX_IS_FORCE(im)   (((im) == GRT_SRC_M_VF_INDEX) || ((im) == GRT_SRC_M_HF_INDEX))

/** 当前模块名，根据所调用模块进行切换 */
extern const char *GRT_MODULE_NAME;

/** 当前 grt 可执行文件路径，由主函数记录 argv[0] */
extern const char *GRT_EXECUTABLE;

/** 共有的命令行处理语句 */ 
#define GRT_Common_Options_in_Switch(X) \
    /** 帮助 */  \
    case 'h': \
        print_help(); \
        exit(EXIT_SUCCESS); \
        break; \
    /** 参数缺失 */  \
    case ':': \
        GRTMissArgsError(X, ""); \
        break; \
    /** 非法选项 */  \
    case '?': \
    default: \
        GRTInvalidOptionError(X, ""); \
        break; \


/** 分别对应爆炸源(0阶)，垂直力源(0阶)，水平力源(1阶)，剪切源(0,1,2阶) */ 
extern const int GRT_SRC_M_ORDERS[GRT_SRC_M_NUM];

/** 不同震源类型使用的格林函数类型，0为Gij，1为格林函数导数Gij,k */
extern const int GRT_SRC_M_GTYPES[GRT_SRC_M_NUM];

/** 不同震源，不同阶数的名称简写，用于命名 */
extern const char *GRT_SRC_M_NAME_ABBR[GRT_SRC_M_NUM];

/** q, w, v 名称代号 */
extern const char GRT_QWV_CODES[];

/** ZRT三分量代号 */
extern const char GRT_ZRT_CODES[];

/** ZNE三分量代号 */
extern const char GRT_ZNE_CODES[];

/** 合成时可选的震源类型 */
typedef enum {
    GRT_SYN_EX = 0,
    GRT_SYN_SF,
    GRT_SYN_DC,
    GRT_SYN_TS,
    GRT_SYN_MT,
} GRT_SYN_TYPE;

/** 合成时可选的震源类型全称, 与 GRT_SYN_TYPE 一一对应 */
extern const char *srcTypeFullName[];

/** 合成震源类型缩写，与 GRT_SYN_TYPE 一一对应 */
extern const char *const GRT_SYN_TYPE_NAMES[];

/** 在矩阵计算中是否使用高精度计算的一些技巧 */
extern bool GRT_USE_HIGH_PRECISION;
#pragma omp threadprivate(GRT_USE_HIGH_PRECISION)

/** 频散类型 */
typedef enum {
    GRT_DISPERSION_RAYL = 0, 
    GRT_DISPERSION_LOVE,
} DISPER_TYPE;

/**
 * 设置OpenMP多线程数
 * 
 * @param[in]  num_threads  线程数
 */
void grt_set_num_threads(int num_threads);

/**
 * 根据当前 OpenMP 配置和任务数量获取并行线程数，未启用 OpenMP 时返回 1
 * @param[in]  ntasks  并行任务数量，必须为正；传入 -1 时转换为 size_t 最大值，不限制线程数
 * @return     不超过任务数量的线程数
 */
int grt_get_num_threads(size_t ntasks);

/** 获取当前线程编号，未启用 OpenMP 时返回 0 */
int grt_get_thread_index();
