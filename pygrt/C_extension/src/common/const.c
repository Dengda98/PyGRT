/**
 * @file   const.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-04-25
 * 
 * 将全局变量放在该文件中
 */

#include <stdbool.h>

#include "grt/common/const.h"

/** 当前模块名，根据所调用模块进行切换 */
const char *GRT_MODULE_NAME = "grt";

/** 当前 grt 可执行文件路径，由主函数记录 argv[0] */
const char *GRT_EXECUTABLE = GRT_MAIN_COMMAND;



/** 分别对应爆炸源(0阶)，垂直力源(0阶)，水平力源(1阶)，剪切源(0,1,2阶) */ 
const int GRT_SRC_M_ORDERS[GRT_SRC_M_NUM] = {0, 0, 1, 0, 1, 2};

/** 不同震源类型使用的格林函数类型，0为Gij，1为格林函数导数Gij,k */
const int GRT_SRC_M_GTYPES[GRT_SRC_M_NUM] = {1, 0, 0, 1, 1, 1};

/** 不同震源，不同阶数的名称简写，用于命名 */
const char *GRT_SRC_M_NAME_ABBR[GRT_SRC_M_NUM] = {"EX", "VF", "HF", "DD", "DS", "SS"};

/** q, w, v 名称代号 */
const char GRT_QWV_CODES[] = {'q', 'w', 'v'};

/** ZRT三分量代号 */
const char GRT_ZRT_CODES[] = {'Z', 'R', 'T'};

/** ZNE三分量代号 */
const char GRT_ZNE_CODES[] = {'Z', 'N', 'E'};

/** 合成时可选的震源类型全称, 与 GRT_SYN_TYPE 一一对应 */
const char *srcTypeFullName[] = {
    "Explosion", 
    "Single Force", 
    "Shear", 
    "Tension", 
    "Moment Tensor", 
};

const char *const GRT_SYN_TYPE_NAMES[] = {"EX", "SF", "DC", "TS", "MT"};

/** 在 Rayleigh 波零点细化和参考层选择时提高 2x2 复矩阵乘法的中间精度 */
bool GRT_USE_HIGH_PRECISION = false;

void grt_set_num_threads(int num_threads){
#ifdef _OPENMP
    omp_set_num_threads(num_threads);
#else
    (void)num_threads;
#endif
}

int grt_get_num_threads(size_t ntasks)
{
    // 线程数不超过实际任务数，避免分配无用的累加缓冲
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    return GRT_MIN((size_t)threads, ntasks);
}

int grt_get_thread_index()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}
