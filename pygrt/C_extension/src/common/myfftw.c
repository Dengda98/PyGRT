/**
 * @file   myfftw.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-08
 * 
 * 使用FFTW的辅助结构体和函数
 * 
 */

#include <string.h>
#include "grt/common/myfftw.h"
#include "grt/common/checkerror.h"

#define X(T, s, S) \
static FFTW##S##_HOLDER *  grt_init_fftw##s##_holder(const size_t nt, const real_t dt, const size_t nf_valid, const real_t df)\
{\
    FFTW##S##_HOLDER *fh = GRT_SAFE_CALLOC(1, sizeof(FFTW##S##_HOLDER));\
    fh->nt = nt;\
    fh->dt = dt;\
    fh->nf_valid = nf_valid;\
    fh->nf = nt/2+1;\
    fh->df = df;\
    fh->w_t = GRT_SAFE_CALLOC(nt, sizeof(T));\
    fh->W_f = (fftw##s##_complex*)fftw##s##_malloc(sizeof(fftw##s##_complex) * fh->nf);\
    memset(fh->w_t, 0, sizeof(T)*nt);\
    memset(fh->W_f, 0, sizeof(fftw##s##_complex)*fh->nf);\
    if (!fh->W_f) {\
        GRTRaiseError("Failed to allocate arrays.\n");\
    }\
    return fh;\
}\
\
\
void grt_reset_fftw##s##_holder_zero(FFTW##S##_HOLDER *fh)\
{\
    memset(fh->w_t, 0, sizeof(T)*fh->nt);\
    memset(fh->W_f, 0, sizeof(fftw##s##_complex)*fh->nf);\
}\
\
\
FFTW##S##_HOLDER * grt_create_fftw##s##_holder_C2R_1D(const size_t nt, const real_t dt, const size_t nf_valid, const real_t df)\
{\
    FFTW##S##_HOLDER * fh = grt_init_fftw##s##_holder(nt, dt, nf_valid, df);\
    fh->plan = fftw##s##_plan_dft_c2r_1d(nt, fh->W_f, fh->w_t, FFTW_ESTIMATE);\
    return fh;\
}\
\
\
FFTW##S##_HOLDER * grt_create_fftw##s##_holder_R2C_1D(const size_t nt, const real_t dt, const size_t nf_valid, const real_t df)\
{\
    FFTW##S##_HOLDER * fh = grt_init_fftw##s##_holder(nt, dt, nf_valid, df);\
    fh->plan = fftw##s##_plan_dft_r2c_1d(nt, fh->w_t, fh->W_f, FFTW_ESTIMATE);\
    return fh;\
}\
\
\
void grt_destroy_fftw##s##_holder(FFTW##S##_HOLDER *fh)\
{\
    if (fh) {\
        fftw##s##_destroy_plan(fh->plan);\
        GRT_SAFE_FREE_PTR(fh->w_t);\
        GRT_SAFE_FFTW_FREE_PTR(fh->W_f, s);\
        GRT_SAFE_FREE_PTR(fh);\
    }\
}\
\
\
void grt_naive_inverse_transform_##T(FFTW##S##_HOLDER *fh)\
{\
    size_t nt = fh->nt;\
    size_t nf = fh->nf;\
    size_t nf_valid = fh->nf_valid;\
    T f;\
    for(size_t i = 0; i < nt; i++) {\
        T t = i*fh->dt;\
        fh->w_t[i] = 0.0;\
        /*单独处理零频*/\
        if(fh->f0 == 0.0)  fh->w_t[i] += creal(fh->W_f[0]); \
        /*对频率点进行求和（数值积分）*/\
        for(size_t k = 1; k < nf_valid; ++k) {\
            f = k*fh->df + fh->f0;\
            /*只有输出网格的奈奎斯特频点不再配对*/\
            if(nt % 2 == 0 && k == nf-1){\
                fh->w_t[i] += creal(fh->W_f[k]) * cos(PI2 * f * t);\
            } else {\
                fh->w_t[i] += 2.0*creal(fh->W_f[k] * exp(I * PI2 * f * t));\
            }\
        }\
    }\
}\

FOR_EACH_FFTW_TYPE
#undef X

FFTW_HOLDER *grt_create_fftw_holder_upsampled(size_t nt, real_t dt, size_t upsample_n)
{
    real_t df = 1.0 / (nt * dt);
    FFTW_HOLDER *fh = grt_create_fftw_holder_C2R_1D(nt*upsample_n, dt/upsample_n, nt/2 + 1, df);
    fh->split_nyquist = upsample_n > 1 && nt % 2 == 0;
    return fh;
}

void grt_inverse_spectrum(FFTW_HOLDER *fh, const cplx_t *spectrum, real_t phase_time, int sgn)
{
    // 反变换可能改写工作数组，每次填入有效频谱前清零
    grt_reset_fftw_holder_zero(fh);
    cplx_t phase = exp(I * PI2 * fh->df * phase_time);
    cplx_t factor = sgn;
    for(size_t i = 0; i < fh->nf_valid; ++i){
        fh->W_f[i] = spectrum[i] * factor;
        factor *= phase;
    }

    // 偶数点升采样后，原奈奎斯特频点变为一对正负频点，平分相移后的实部
    if(fh->split_nyquist){
        size_t last = fh->nf_valid - 1;
        fh->W_f[last] = 0.5 * creal(fh->W_f[last]);
    }

    if(fh->naive_inv){
        grt_naive_inverse_transform_double(fh);
    } else {
        fftw_execute(fh->plan);
    }
}
