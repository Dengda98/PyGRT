/**
 * @file   grnspec.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-04
 * 
 * 将格林函数频谱用一个结构体包裹
 *   
 *                 
 */

#include <string.h>

#include "grt/dynamic/grnspec.h"
#include "grt/dynamic/signals.h"
#include "grt/common/checkerror.h"

void grt_grnspec_allocate_u(GRNSPEC *grn)
{
    grn->u = GRT_SAFE_CALLOC(grn->nr, sizeof(*grn->u));
    grn->uiz = (grn->calc_upar)? GRT_SAFE_CALLOC(grn->nr, sizeof(*grn->uiz)) : NULL;
    grn->uir = (grn->calc_upar)? GRT_SAFE_CALLOC(grn->nr, sizeof(*grn->uir)) : NULL;

    for(size_t ir = 0; ir < grn->nr; ++ir){
        GRT_LOOP_ChnlGrid(im, c){
            grn->u[ir][im][c] = GRT_SAFE_CALLOC(grn->nf, sizeof(cplx_t));
            if(grn->uiz)  grn->uiz[ir][im][c] = GRT_SAFE_CALLOC(grn->nf, sizeof(cplx_t));
            if(grn->uir)  grn->uir[ir][im][c] = GRT_SAFE_CALLOC(grn->nf, sizeof(cplx_t));
        }
    }
}

void grt_grnspec_free_u(GRNSPEC *grn)
{
    for(size_t ir = 0; ir < grn->nr; ++ir){
        GRT_LOOP_ChnlGrid(im, c){
            GRT_SAFE_FREE_PTR(grn->u[ir][im][c]);
            if(grn->uiz) GRT_SAFE_FREE_PTR(grn->uiz[ir][im][c]);
            if(grn->uir) GRT_SAFE_FREE_PTR(grn->uir[ir][im][c]);
        }
    }
    GRT_SAFE_FREE_PTR(grn->u);
    GRT_SAFE_FREE_PTR(grn->uiz);
    GRT_SAFE_FREE_PTR(grn->uir);
}

/**
 * 计算频带一端的半余弦窗权重
 * @param[in]  offset  频点到该端的距离，Hz
 * @param[in]  width   该端的窗宽，Hz
 */
static real_t taper_weight(real_t offset, real_t width)
{
    if(width == 0.0 || offset >= width) {
        return 1.0;
    }
    if(offset <= 0.0) {
        return 0.0;
    }
    return 0.5 * (1.0 - cos(PI * offset / width));
}

void grt_grnspec_taper(GRNSPEC *grn, real_t freq1, real_t freq2, real_t taper_low, real_t taper_high)
{
    // 只选中一个频点时保留原始频谱
    if(grn->nf1 == grn->nf2 || (taper_low == 0.0 && taper_high == 0.0)) {
        return;
    }

    // 以连续频带定义窗宽，端点不向离散频点取整
    real_t bandwidth = freq2 - freq1;
    real_t low = bandwidth * taper_low;
    real_t high = bandwidth * taper_high;

    // 仅存储非负频率，负频率由共轭对称性自动获得相同权重
    for(size_t iw = grn->nf1; iw <= grn->nf2; ++iw) {
        real_t freq = grn->freqs[iw];
        real_t weight = taper_weight(freq - freq1, low) * taper_weight(freq2 - freq, high);
        if(weight == 1.0) {
            continue;
        }
        for(size_t ir = 0; ir < grn->nr; ++ir) {
            GRT_LOOP_ChnlGrid(im, c) {
                grn->u[ir][im][c][iw] *= weight;
                if(grn->calc_upar) {
                    grn->uiz[ir][im][c][iw] *= weight;
                    grn->uir[ir][im][c][iw] *= weight;
                }
            }
        }
    }
}

/**
 * 反变换一条格林函数，补偿虚频率并写出 SAC
 * @param[in]      srcname          基本源型名称
 * @param[in]      ch               输出分量
 * @param[in,out]  fh               反傅里叶变换缓冲
 * @param[in]      wI               虚频率
 * @param[in,out]  sac              当前震中距 SAC 模板及波形缓冲
 * @param[in]      s_output_subdir  SAC 输出目录
 * @param[in]      s_prefix         位移或空间导数前缀
 * @param[in]      sgn              分量符号
 * @param[in]      skipImagComps    是否跳过虚频率补偿
 * @param[in]      grncplx          当前分量频谱
 */
static void write_one_to_sac(
    const char *srcname, const char ch, FFTW_HOLDER *fh, const real_t wI,
    SACTRACE *sac, const char *s_output_subdir, const char *s_prefix,
    const int sgn, bool skipImagComps, const cplx_t *grncplx)
{
    snprintf(sac->hd.kcmpnm, sizeof(sac->hd.kcmpnm), "%s%s%c", s_prefix, srcname, ch);
    
    char *s_outpath = NULL;
    GRT_SAFE_ASPRINTF(&s_outpath, "%s/%s.sac", s_output_subdir, sac->hd.kcmpnm);

    // 反变换会修改工作数组，每个分量都需先清零
    grt_reset_fftw_holder_zero(fh);
    
    // 将有效频谱复制到工作数组，并按 SAC 起点加入时间平移
    cplx_t cfac, ccoef;
    cfac = exp(I * PI2 * fh->df * sac->hd.b);
    ccoef = sgn;
    // 只赋值有效频点，其余频点保持为零
    for(size_t i = 0; i < fh->nf_valid; ++i) {
        fh->W_f[i] = grncplx[i] * ccoef;
        ccoef *= cfac;
    }

    if(!fh->naive_inv) {
        // 执行 FFT 反变换
        fftw_execute(fh->plan);
    } else {
        grt_naive_inverse_transform_double(fh);
    }

    // 归一化并补偿虚频率，最后转为 SAC 所需的单精度波形
    real_t fac, coef;
    coef = fh->df;
    fac = 1.0;
    if(!skipImagComps) {
        coef *= exp(sac->hd.b * wI);
        fac = exp(wI * fh->dt);
    }
    for(size_t i = 0; i < fh->nt; ++i) {
        sac->data[i] = fh->w_t[i] * coef;
        coef *= fac;
    }
    
    // 按基本源型、空间导数前缀和分量名保存到输出目录
    grt_write_SACTRACE(s_outpath, sac);

    GRT_SAFE_FREE_PTR(s_outpath);
}

void grt_grnspec_save_waveforms(
    const SACHEAD *refhead, const GRNSPEC *grn, const real_t (*travtPS)[2], const real_t *begintimes,
    char *const *outputdirs, FFTW_HOLDER *fh,
    const char *validChnls, const bool skipImagComps, const bool saveEX, const bool saveVF, const bool saveHF, const bool saveDC)
{
    SACTRACE *sac = grt_new_SACTRACE(fh->dt, fh->nt, 0);
    sac->hd = *refhead;

    // 频谱计算方式由求解器决定，反变换及 SAC 输出统一处理文件格式和分量符号
    for(size_t ir = 0; ir < grn->nr; ++ir) {
        real_t dist = grn->rs[ir];
        sac->hd.dist = dist;

        // 文件保存子目录
        const char *dirpath = outputdirs[ir];
        GRTCheckMakeDir(dirpath);

        // 计算理论走时
        sac->hd.t0 = travtPS[ir][0];
        strcpy(sac->hd.kt0, "P");
        sac->hd.t1 = travtPS[ir][1];
        strcpy(sac->hd.kt1, "S");

        // 时间延迟
        grt_sachead_set_begin(&sac->hd, grt_sample_aligned_time(begintimes[ir], fh->dt));

        GRT_LOOP_ChnlGrid(im, c) {
            if(strchr(validChnls, GRT_ZRT_CODES[c]) == NULL)  continue;

            if(!saveEX && im == GRT_SRC_M_EX_INDEX)  continue;
            if(!saveVF && im == GRT_SRC_M_VF_INDEX)  continue;
            if(!saveHF && im == GRT_SRC_M_HF_INDEX)  continue;
            if(!saveDC && im >= GRT_SRC_M_DD_INDEX)  continue;

            int modr = GRT_SRC_M_ORDERS[im];
            int sgn = 1;

            // 零阶源型没有 T 分量，Z 分量统一使用向上的符号约定
            if(modr == 0 && GRT_ZRT_CODES[c] == 'T')  continue;

            sgn = (GRT_ZRT_CODES[c] == 'Z') ? -1 : 1;

            char ch = GRT_ZRT_CODES[c];

            write_one_to_sac(GRT_SRC_M_NAME_ABBR[im], ch, fh, grn->wI, sac, dirpath, "", sgn, skipImagComps, grn->u[ir][im][c]);

            if(grn->calc_upar) {
                write_one_to_sac(GRT_SRC_M_NAME_ABBR[im], ch, fh, grn->wI, sac, dirpath, "z", sgn*(-1), skipImagComps, grn->uiz[ir][im][c]);
                write_one_to_sac(GRT_SRC_M_NAME_ABBR[im], ch, fh, grn->wI, sac, dirpath, "r", sgn,      skipImagComps, grn->uir[ir][im][c]);
            }
        }
    }
    grt_free_SACTRACE(sac);
}
