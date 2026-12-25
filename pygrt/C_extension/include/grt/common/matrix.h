/**
 * @file   matrix.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * 小矩阵的加、减、乘、除、求逆等操作，由于均为小型数组操作，所有函数均为内联函数               
 */

#pragma once

#include <stdio.h>
#include "grt/common/const.h"

#define GRT_INIT_ZERO_2x2_MATRIX {{0, 0}, {0, 0}}   ///< 初始化复数0矩阵
#define GRT_INIT_IDENTITY_2x2_MATRIX {{1, 0}, {0, 1}}  ///< 初始化复数单位阵

/**
 * 计算两个相容复矩阵的积
 *
 * @param[in]     m1            M1矩阵行数
 * @param[in]     n1            M1矩阵列数
 * @param[in]     p1            M2矩阵列数
 * @param[in]     M1            M1矩阵
 * @param[in]     M2            M2矩阵
 * @param[out]    M             积矩阵 M1 * M2
 */
static inline GCC_ALWAYS_INLINE void grt_cmatmxn_mul(size_t m1, size_t n1, size_t p1, const cplx_t M1[m1][n1], const cplx_t M2[n1][p1], cplx_t M[m1][p1]){
    size_t m, n, k;
    cplx_t M0[m1][p1];
    for(m = 0; m < m1; ++m){
        for(n = 0; n < p1; ++n){
            M0[m][n] = 0.0;
            for(k = 0; k < n1; ++k){
                M0[m][n] += M1[m][k] * M2[k][n];
            }
        }
    }

    for(m = 0; m < m1; ++m){
        for(n = 0; n < p1; ++n){
            M[m][n] = M0[m][n];
        }
    }
}

/**
 * 计算mxn复矩阵的和
 *
 * @param[in]     m1            矩阵行数
 * @param[in]     n1            矩阵列数
 * @param[in]     M1            矩阵1
 * @param[in]     M2            矩阵2
 * @param[out]    M             和矩阵 M1 + M2
 */
static inline GCC_ALWAYS_INLINE void grt_cmatmxn_add(size_t m1, size_t n1, const cplx_t M1[m1][n1], const cplx_t M2[m1][n1], cplx_t M[m1][n1]){
    size_t m, n;
    for(m = 0; m < m1; ++m){
        for(n = 0; n < n1; ++n){
            M[m][n] = M1[m][n] + M2[m][n];
        }
    }
}

/**
 * 计算mxn复矩阵的差
 *
 * @param[in]     m1            矩阵行数
 * @param[in]     n1            矩阵列数
 * @param[in]     M1            矩阵1
 * @param[in]     M2            矩阵2
 * @param[out]    M             差矩阵 M1 - M2
 */
static inline GCC_ALWAYS_INLINE void grt_cmatmxn_sub(size_t m1, size_t n1, const cplx_t M1[m1][n1], const cplx_t M2[m1][n1], cplx_t M[m1][n1]){
    size_t m, n;
    for(m = 0; m < m1; ++m){
        for(n = 0; n < n1; ++n){
            M[m][n] = M1[m][n] - M2[m][n];
        }
    }
}

// 复方阵接口以正整数 n 为阶数，输入与输出可以是同一矩阵

/**
 * 计算复方阵的逆，行列式为零时报错退出
 *
 * @param[in]     n       矩阵阶数，目前仅支持 2
 * @param[in]     M       原矩阵
 * @param[out]    invM    逆矩阵
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_inv(size_t n, const cplx_t M[n][n], cplx_t invM[n][n]){
    if(n != 2){
        GRTRaiseError("Matrix inversion is only implemented for size 2 (got %zu).", n);
    }

    cplx_t M00 = M[0][0];
    cplx_t M01 = M[0][1];
    cplx_t M10 = M[1][0];
    cplx_t M11 = M[1][1];
    cplx_t det = M00*M11 - M01*M10;
    if(det == 0.0){
        GRTRaiseError("Cannot invert a singular 2x2 matrix (det = 0).");
    }
    det = 1.0 / det;

    invM[0][0] = M11 * det;
    invM[0][1] = - M01 * det;
    invM[1][0] = - M10 * det;
    invM[1][1] = M00 * det;
}

/**
 * 计算两个复方阵的和
 *
 * @param[in]     n     矩阵阶数
 * @param[in]     M1    左矩阵
 * @param[in]     M2    右矩阵
 * @param[out]    M     M1 + M2
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_add(size_t n, const cplx_t M1[n][n], const cplx_t M2[n][n], cplx_t M[n][n]){
    grt_cmatmxn_add(n, n, M1, M2, M);
}

/**
 * 计算两个复方阵的差
 *
 * @param[in]     n     矩阵阶数
 * @param[in]     M1    左矩阵
 * @param[in]     M2    右矩阵
 * @param[out]    M     M1 - M2
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_sub(size_t n, const cplx_t M1[n][n], const cplx_t M2[n][n], cplx_t M[n][n]){
    grt_cmatmxn_sub(n, n, M1, M2, M);
}

/**
 * 计算单位阵与复方阵的差
 *
 * @param[in]        n    矩阵阶数
 * @param[in,out]    M    输入原矩阵，输出 I - M
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_one_sub(size_t n, cplx_t M[n][n]){
    for(size_t i = 0; i < n; ++i){
        for(size_t j = 0; j < n; ++j){
            M[i][j] = (i == j) ? 1.0 - M[i][j] : -M[i][j];
        }
    }
}

/**
 * 复方阵赋值
 *
 * @param[in]     n     矩阵阶数
 * @param[in]     M1    源矩阵
 * @param[out]    M2    目标矩阵
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_assign(size_t n, const cplx_t M1[n][n], cplx_t M2[n][n]){
    for(size_t i = 0; i < n; ++i){
        for(size_t j = 0; j < n; ++j){
            M2[i][j] = M1[i][j];
        }
    }
}

/**
 * 以 long double complex 计算二阶复方阵的积
 *
 * @param[in]     M1    左矩阵
 * @param[in]     M2    右矩阵
 * @param[out]    M     M1 * M2
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_mul_2_highprec(const cplx_t M1[2][2], const cplx_t M2[2][2], cplx_t M[2][2]){
    cplx_t tmp[2][2];
    for(size_t i = 0; i < 2; ++i){
        for(size_t j = 0; j < 2; ++j){
            tmp[i][j] = (long double complex)M1[i][0] * M2[0][j] + (long double complex)M1[i][1] * M2[1][j];
        }
    }
    grt_cmat_assign(2, tmp, M);
}

/**
 * 以双精度计算二阶复方阵的积
 *
 * @param[in]     M1    左矩阵
 * @param[in]     M2    右矩阵
 * @param[out]    M     M1 * M2
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_mul_2_lowprec(const cplx_t M1[2][2], const cplx_t M2[2][2], cplx_t M[2][2]){
    cplx_t tmp[2][2];
    for(size_t i = 0; i < 2; ++i){
        for(size_t j = 0; j < 2; ++j){
            tmp[i][j] = M1[i][0] * M2[0][j] + M1[i][1] * M2[1][j];
        }
    }
    grt_cmat_assign(2, tmp, M);
}

/**
 * 计算二阶复方阵的积，在 Rayleigh 波零点细化和参考层选择时提高中间计算精度
 *
 * @param[in]     M1    左矩阵
 * @param[in]     M2    右矩阵
 * @param[out]    M     M1 * M2
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_mul_2(const cplx_t M1[2][2], const cplx_t M2[2][2], cplx_t M[2][2]){
    if(GRT_USE_HIGH_PRECISION){
        grt_cmat_mul_2_highprec(M1, M2, M);
    } else {
        grt_cmat_mul_2_lowprec(M1, M2, M);
    }
}

/**
 * 计算复方阵的积，三阶矩阵始终使用双精度
 *
 * @param[in]     n     矩阵阶数，2 或 3
 * @param[in]     M1    左矩阵
 * @param[in]     M2    右矩阵
 * @param[out]    M     M1 * M2
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_mul(size_t n, const cplx_t M1[n][n], const cplx_t M2[n][n], cplx_t M[n][n]){
    if(n == 2){
        grt_cmat_mul_2(M1, M2, M);
    } else if(n == 3){
        // 展开三项内积，全部算完再写回，允许 M 与任一输入矩阵重合
        cplx_t tmp[3][3];
        for(size_t i = 0; i < 3; ++i){
            for(size_t j = 0; j < 3; ++j){
                tmp[i][j] = M1[i][0] * M2[0][j] + M1[i][1] * M2[1][j] + M1[i][2] * M2[2][j];
            }
        }
        grt_cmat_assign(3, tmp, M);
    } else {
        GRTRaiseError("Matrix multiplication is only implemented for sizes 2 and 3 (got %zu).", n);
    }
}

/**
 * 计算复方阵与常量的积
 *
 * @param[in]     n     矩阵阶数
 * @param[in]     M1    原矩阵
 * @param[in]     k0    复常量
 * @param[out]    M     M1 * k0
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_k(size_t n, const cplx_t M1[n][n], cplx_t k0, cplx_t M[n][n]){
    for(size_t i = 0; i < n; ++i){
        for(size_t j = 0; j < n; ++j){
            M[i][j] = M1[i][j] * k0;
        }
    }
}

/**
 * 计算 m1 行 n1 列复矩阵与复列向量的积，允许原地更新向量
 *
 * @param[in]     m1    矩阵行数
 * @param[in]     n1    矩阵列数
 * @param[in]     M1    复矩阵
 * @param[in]     M2    长度为 n1 的输入向量
 * @param[out]    M     长度为 m1 的输出向量
 */
static inline GCC_ALWAYS_INLINE void grt_cmatmx1_mul(size_t m1, size_t n1, const cplx_t M1[m1][n1], const cplx_t M2[n1], cplx_t M[m1]){
    cplx_t tmp[m1];
    for(size_t i = 0; i < m1; ++i){
        tmp[i] = M1[i][0] * M2[0];
        for(size_t j = 1; j < n1; ++j){
            tmp[i] += M1[i][j] * M2[j];
        }
    }
    for(size_t i = 0; i < m1; ++i){
        M[i] = tmp[i];
    }
}

/**
 * 计算复方阵与复列向量的积，允许原地更新向量
 *
 * @param[in]     n    矩阵阶数
 * @param[in]     M    复方阵
 * @param[in]     x    输入向量
 * @param[out]    y    M * x
 */
static inline GCC_ALWAYS_INLINE void grt_cmat_vec_mul(size_t n, const cplx_t M[n][n], const cplx_t x[n], cplx_t y[n]){
    grt_cmatmx1_mul(n, n, M, x, y);
}

/** 
 * 计算mxn复矩阵的转置矩阵(不共轭)
 * 
 * @param[in]     m1            M1矩阵行数
 * @param[in]     n1            M1矩阵列数
 * @param[in]     M1            M1矩阵 
 * @param[out]    M2            M2矩阵 (M1^T)
 */
inline GCC_ALWAYS_INLINE void grt_cmatmxn_transpose(size_t m1, size_t n1, const cplx_t M1[m1][n1], cplx_t M2[n1][m1]){
    size_t m, n;
    cplx_t M0[n1][m1];
    for(m=0; m<m1; ++m){
        for(n=0; n<n1; ++n){
            M0[n][m] = M1[m][n];
        }
    }

    // memcpy(M, M0, sizeof(cplx_t)*m1*p1);
    for(m=0; m<m1; ++m){
        for(n=0; n<n1; ++n){
            M2[n][m] = M0[n][m];
        }
    }
}

/** 
 * 从M1大矩阵中划分Q子矩阵
 * 
 * @param[in]     m1           M1矩阵行数
 * @param[in]     n1           M1矩阵列数
 * @param[in]     M1           M1矩阵 
 * @param[in]     im           子矩阵起始行索引
 * @param[in]     in           子矩阵起始列索引
 * @param[in]     lm           子矩阵行数
 * @param[in]     ln           子矩阵列数
 * @param[out]    Q            子矩阵
 */
inline GCC_ALWAYS_INLINE void grt_cmatmxn_block(size_t m1, size_t n1, const cplx_t M[m1][n1], size_t im, size_t in, size_t lm, size_t ln, cplx_t Q[lm][ln]){
    for(size_t m=0; m<lm; ++m){
        for(size_t n=0; n<ln; ++n){
            Q[m][n] = M[im+m][in+n];
        }
    }
}


/** 
 * 将小矩阵Q填充到M1大矩阵中
 * 
 * @param[in]     m1           M1矩阵行数
 * @param[in]     n1           M1矩阵列数
 * @param[in]     M1           M1矩阵 
 * @param[in]     im           子矩阵起始行索引
 * @param[in]     in           子矩阵起始列索引
 * @param[in]     lm           子矩阵行数
 * @param[in]     ln           子矩阵列数
 * @param[out]    Q            子矩阵
 */
inline GCC_ALWAYS_INLINE void grt_cmatmxn_block_assign(size_t m1, size_t n1, cplx_t M[m1][n1], size_t im, size_t in, size_t lm, size_t ln, const cplx_t Q[lm][ln]){
    for(size_t m=0; m<lm; ++m){
        for(size_t n=0; n<ln; ++n){
            M[im+m][in+n] = Q[m][n];
        }
    }
}


/**
 * 打印矩阵 
 * 
 * @param[in]     m1          M1矩阵行数
 * @param[in]     n1          M1矩阵列数
 * @param[in]     M1          M1矩阵 
 * 
 */
inline GCC_ALWAYS_INLINE void grt_cmatmxn_print(size_t m1, size_t n1, const cplx_t M1[m1][n1]){
    for(size_t i=0; i<m1; ++i){
        for(size_t j=0; j<n1; ++j){
            fprintf(stderr, " %15.5e + J%-15.5e ", creal(M1[i][j]), cimag(M1[i][j]));
        }
        fprintf(stderr, "\n");
    }
    fflush(stderr);
}