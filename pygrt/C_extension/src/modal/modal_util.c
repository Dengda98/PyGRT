/**
 * @file   modal_util.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-08
 * 
 *     频散相关的辅助函数
 * 
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "grt/modal/modal_util.h"
#include "grt/common/model.h"
#include "grt/common/const.h"
#include "grt/common/mynetcdf.h"
#include "grt/common/checkerror.h"




/** 统计展平后的 freqmode 点数 */
static size_t count_nfreqmode(const EIGENV *eigv, size_t nf)
{
    size_t nfm = 0;
    for(size_t iw = 0; iw < nf; ++iw){
        nfm += eigv[iw].n;
    }
    return nfm;
}

/** 取 mode 维长度：至少为已有 nmode，且不小于各频率实际根数 */
static size_t count_nmode(const EIGENV *eigv, size_t nf, size_t nmode)
{
    for(size_t iw = 0; iw < nf; ++iw){
        nmode = GRT_MAX(nmode, eigv[iw].n);
    }
    return nmode;
}

/** 写入 isRayl 全局属性 */
static void nc_put_isRayl(int ncid, DISPER_TYPE wtype)
{
    int isRayl_int = (int)(wtype == GRT_DISPERSION_RAYL);
    NC_CHECK(NC_FUNC_INT(nc_put_att)(ncid, NC_GLOBAL, "isRayl", NC_INT, 1, &isRayl_int));
}

/** 定义 freq / freqmode / mode 维及 freq、cnum、mode 变量 */
static void nc_def_freq_freqmode(
    int ncid, size_t nf, size_t nfm, size_t nmode,
    int *f_dimid, int *fm_dimid,
    int *f_varid, int *cnum_varid, int *mode_varid)
{
    int n_dimid;
    NC_CHECK(nc_def_dim(ncid, "freq", nf, f_dimid));
    NC_CHECK(nc_def_dim(ncid, "freqmode", nfm, fm_dimid));
    NC_CHECK(nc_def_dim(ncid, "mode", nmode, &n_dimid));
    NC_CHECK(nc_def_var(ncid, "freq", NC_REAL, 1, f_dimid, f_varid));
    NC_CHECK(nc_def_var(ncid, "cnum", NC_INT, 1, f_dimid, cnum_varid));
    NC_CHECK(nc_def_var(ncid, "mode", NC_INT, 1, &n_dimid, mode_varid));
}

/**
 * 写入 freq、cnum、mode(mode) 以及展平后的 c / u / ciref
 * u_varid / ciref_varid 为负表示不写入对应变量
 */
static void nc_put_freq_freqmode(
    int ncid, size_t nf, size_t nfm, size_t nmode,
    const real_t *freqs, const EIGENV *eigv, const size_t *modes,
    int f_varid, int cnum_varid, int mode_varid,
    int c_varid, int u_varid, int ciref_varid)
{
    NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, f_varid, freqs));

    int *cnum = GRT_SAFE_CALLOC(nf, sizeof(int));
    int *mode_vals = GRT_SAFE_CALLOC(nmode, sizeof(int));
    real_t *c_flat = GRT_SAFE_CALLOC(nfm, sizeof(real_t));
    real_t *u_flat = (u_varid >= 0) ? GRT_SAFE_CALLOC(nfm, sizeof(real_t)) : NULL;
    int *ciref_flat = (ciref_varid >= 0) ? GRT_SAFE_CALLOC(nfm, sizeof(int)) : NULL;

    for(size_t i = 0; i < nmode; ++i){
        mode_vals[i] = (modes != NULL) ? (int)modes[i] : (int)i;
    }

    size_t k = 0;
    for(size_t iw = 0; iw < nf; ++iw){
        cnum[iw] = (int)eigv[iw].n;
        for(size_t ic = 0; ic < eigv[iw].n; ++ic){
            c_flat[k] = eigv[iw].c_roots[ic];
            if(u_flat != NULL)     u_flat[k] = eigv[iw].u_roots[ic];
            if(ciref_flat != NULL) ciref_flat[k] = (int)eigv[iw].c_roots_iref[ic];
            k++;
        }
    }

    NC_CHECK(NC_FUNC_INT(nc_put_var)(ncid, cnum_varid, cnum));
    NC_CHECK(NC_FUNC_INT(nc_put_var)(ncid, mode_varid, mode_vals));
    if(c_varid >= 0){
        NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, c_varid, c_flat));
    }
    if(u_varid >= 0){
        NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, u_varid, u_flat));
    }
    if(ciref_varid >= 0){
        NC_CHECK(NC_FUNC_INT(nc_put_var)(ncid, ciref_varid, ciref_flat));
    }

    GRT_SAFE_FREE_PTR(cnum);
    GRT_SAFE_FREE_PTR(mode_vals);
    GRT_SAFE_FREE_PTR(c_flat);
    GRT_SAFE_FREE_PTR(u_flat);
    GRT_SAFE_FREE_PTR(ciref_flat);
}


void grt_output_cdisp(
    const char *filepath, const char *full_command, const MODEL1D *mod1d, EIGENV_INFO *eigmet)
{
    if(mod1d == NULL || mod1d->modelname == NULL || mod1d->nmodarr == 0 || mod1d->modarr == NULL){
        GRTRaiseError("modelname/modarr must be non-empty when writing dispersion.");
    }

    const size_t nlayer = mod1d->nmodarr;
    const real_t (*modarr)[GRT_MODARR_NCOL] = (const real_t (*)[GRT_MODARR_NCOL])mod1d->modarr;

    int ncid, f_dimid, fm_dimid;
    int f_varid, mode_varid;
    int c_varid, ciref_varid = -1, cnum_varid;
    int layer_dimid, param_dimid, model_varid;

    EIGENV *eigv = eigmet->eigv;
    size_t nfm = count_nfreqmode(eigv, eigmet->nf);
    size_t nmode = count_nmode(eigv, eigmet->nf, 0);
    if(nfm == 0){
        GRTRaiseError("No eigenvalues were found, please check.");
    }

    // 创建 NC 文件
    NC_CHECK(nc_create(filepath, NC_CLOBBER, &ncid));

    // 写入生成频散的命令和模型名
    NC_CHECK(nc_put_att_text(ncid, NC_GLOBAL, "command", strlen(full_command), full_command));
    NC_CHECK(nc_put_att_text(ncid, NC_GLOBAL, "modelname", strlen(mod1d->modelname), mod1d->modelname));

    NC_CHECK(NC_FUNC_REAL(nc_put_att)(ncid, NC_GLOBAL, "cmin", NC_REAL, 1, &eigmet->cmin));
    NC_CHECK(NC_FUNC_REAL(nc_put_att)(ncid, NC_GLOBAL, "cmax", NC_REAL, 1, &eigmet->cmax));
    int topbound = mod1d->topbound;
    int botbound = mod1d->botbound;
    NC_CHECK(nc_put_att_int(ncid, NC_GLOBAL, "topbound", NC_INT, 1, &topbound));
    NC_CHECK(nc_put_att_int(ncid, NC_GLOBAL, "botbound", NC_INT, 1, &botbound));

    // 定义维度和变量
    nc_def_freq_freqmode(ncid, eigmet->nf, nfm, nmode, &f_dimid, &fm_dimid, &f_varid, &cnum_varid, &mode_varid);
    NC_CHECK(nc_def_dim(ncid, "layer", nlayer, &layer_dimid));
    NC_CHECK(nc_def_dim(ncid, "model_param", GRT_MODARR_NCOL, &param_dimid));
    {
        int model_dimids[2] = {layer_dimid, param_dimid};
        NC_CHECK(nc_def_var(ncid, "model", NC_REAL, 2, model_dimids, &model_varid));
    }
    NC_CHECK(nc_def_var(ncid, "c", NC_REAL, 1, &fm_dimid, &c_varid));
    if(eigmet->build_iref){
        NC_CHECK(nc_def_var(ncid, "ciref", NC_INT, 1, &fm_dimid, &ciref_varid));
    }

    nc_put_isRayl(ncid, eigmet->wtype);

    // 结束定义模式
    NC_CHECK(nc_enddef(ncid));

    // 写入数据
    nc_put_freq_freqmode(
        ncid, eigmet->nf, nfm, nmode, eigmet->freqs, eigv, NULL,
        f_varid, cnum_varid, mode_varid, c_varid, -1, ciref_varid);
    NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, model_varid, (const real_t *)modarr));

    // 关闭文件
    NC_CHECK(nc_close(ncid));
}


cplx_t grt_modal_denominator(DISPER_TYPE wtype, real_t k, const cplx_t *egyint)
{
    if(wtype == GRT_DISPERSION_RAYL){
        return 4.0*egyint[1] - 2.0*egyint[2]/k;
    }
    return 4.0*egyint[1];
}


void grt_normalize_eigenfn(EIGENFN_INFO *result, size_t iw, size_t ic)
{
    EIGENFN *mode = &result->eigfn[iw][ic];
    real_t k = PI2*result->freqs[iw] / mode->eigenC;
    cplx_t dom = grt_modal_denominator(result->wtype, k, mode->egyint);
    if(dom == 0.0){
        GRTRaiseError("Zero modal denominator at %g Hz, mode %zu.", result->freqs[iw], result->modes[ic]);
    }

    // D = 4*c*U*I1，先用原始积分计算群速度
    result->eigv[iw].u_roots[ic] = creal(0.25*dom / (mode->eigenC*mode->egyint[0]));

    // 本征函数乘 1/sqrt(D)，能量积分为普通双线性积，除以 D 后合成分母为 1
    if(mode->fn != NULL){
        cplx_t scale = 1.0 / csqrt(dom);
        int ncols = result->wtype == GRT_DISPERSION_RAYL ? GRT_RAYL_DIM : GRT_LOVE_DIM;
        for(size_t iz = 0; iz < result->nz; ++iz){
            for(int j = 0; j < ncols; ++j){
                mode->fn[iz][j] *= scale;
            }
        }
    }
    for(int j = 0; j < GRT_EGYINTS_MAX; ++j){
        mode->egyint[j] /= dom;
    }
}


void grt_group_sensitivity_difference(EIGENFN_INFO *eigfnmet, const EIGENFN_INFO *shifted)
{
    // 循环每个频率
    for(size_t iw = 0; iw < eigfnmet->nf; ++iw){
        if(shifted != NULL && shifted->eigv[iw].n < eigfnmet->eigv[iw].n){
            GRTRaiseError("Too few roots after shifting from %g to %g Hz. A root may have been missed.",
                          eigfnmet->freqs[iw], shifted->freqs[iw]);
        }
        for(size_t ic = 0; ic < eigfnmet->eigv[iw].n; ++ic){
            real_t C = eigfnmet->eigv[iw].c_roots[ic];
            real_t U = eigfnmet->eigv[iw].u_roots[ic];
            real_t UoC = U/C;

            EIGENFN *eigfn = &eigfnmet->eigfn[iw][ic];

            // 循环每一层和物理量
            for(size_t iz = 0; iz < eigfnmet->cpar_nz; ++iz){
                for(int ia = 0; ia < GRT_SNSTVTY_MAX; ++ia){
                    // 没有相邻频点或该阶尚不存在时，频率偏导近似为零
                    cplx_t ddCdwdX = 0.0;
                    if(shifted != NULL){
                        ddCdwdX = shifted->eigfn[iw][ic].csens[iz][ia] - eigfn->csens[iz][ia];
                        ddCdwdX /= shifted->freqs[iw] - eigfnmet->freqs[iw];
                    }
                    else if(iw > 0 && ic < eigfnmet->eigv[iw-1].n){
                        EIGENFN *eigfn_w0 = &eigfnmet->eigfn[iw-1][ic];
                        ddCdwdX = eigfn->csens[iz][ia] - eigfn_w0->csens[iz][ia];
                        ddCdwdX /= eigfnmet->freqs[iw] - eigfnmet->freqs[iw-1];
                    }

                    // 合并公式，计算群速度敏感核
                    eigfn->usens[iz][ia] = UoC * (2.0 - UoC) * eigfn->csens[iz][ia] + GRT_SQUARE(UoC) * eigfnmet->freqs[iw] * ddCdwdX;
                }
            }
        }
    }
}


void grt_group_sensitivity(EIGENFN_INFO *eigfnmet)
{
    grt_group_sensitivity_difference(eigfnmet, NULL);
}


void grt_output_udisp(const char *filepath, EIGENFN_INFO *eigfnmet)
{
    int ncid, f_dimid, fm_dimid;
    int f_varid, mode_varid;
    int c_varid, u_varid, cnum_varid;

    size_t nfm = count_nfreqmode(eigfnmet->eigv, eigfnmet->nf);
    size_t nmode = count_nmode(eigfnmet->eigv, eigfnmet->nf, eigfnmet->nmode);
    if(nfm == 0){
        GRTRaiseError("No eigenvalues were found, please check.");
    }

    // 创建 NC 文件
    NC_CHECK(nc_create(filepath, NC_CLOBBER, &ncid));

    nc_def_freq_freqmode(ncid, eigfnmet->nf, nfm, nmode, &f_dimid, &fm_dimid, &f_varid, &cnum_varid, &mode_varid);
    NC_CHECK(nc_def_var(ncid, "c", NC_REAL, 1, &fm_dimid, &c_varid));
    NC_CHECK(nc_def_var(ncid, "u", NC_REAL, 1, &fm_dimid, &u_varid));

    nc_put_isRayl(ncid, eigfnmet->wtype);

    // 结束定义模式
    NC_CHECK(nc_enddef(ncid));

    nc_put_freq_freqmode(
        ncid, eigfnmet->nf, nfm, nmode, eigfnmet->freqs, eigfnmet->eigv, eigfnmet->modes,
        f_varid, cnum_varid, mode_varid, c_varid, u_varid, -1);

    // 关闭文件
    NC_CHECK(nc_close(ncid));
}


/* 输出本征函数结果 */
void grt_output_eigenfns(const char *filepath, const int ncols, EIGENFN_INFO *eigfnmet)
{
    int ncid, f_dimid, fm_dimid, z_dimid, e_dimid;
    const int ndims = 3;
    int dimids[ndims];
    int f_varid, mode_varid, z_varid;
    int c_varid, cnum_varid;
    int efn_varid;
    const int nw = 2 * ncols; // 分实部和虚部

    size_t nfm = count_nfreqmode(eigfnmet->eigv, eigfnmet->nf);
    size_t nmode = count_nmode(eigfnmet->eigv, eigfnmet->nf, eigfnmet->nmode);
    if(nfm == 0){
        GRTRaiseError("No eigenvalues were found, please check.");
    }

    // 创建 NC 文件
    NC_CHECK(nc_create(filepath, NC_CLOBBER, &ncid));

    nc_def_freq_freqmode(ncid, eigfnmet->nf, nfm, nmode, &f_dimid, &fm_dimid, &f_varid, &cnum_varid, &mode_varid);
    NC_CHECK(nc_def_dim(ncid, "z", eigfnmet->nz, &z_dimid));
    NC_CHECK(nc_def_dim(ncid, "w", nw, &e_dimid));

    dimids[0] = fm_dimid;
    dimids[1] = z_dimid;
    dimids[2] = e_dimid;

    NC_CHECK(nc_def_var(ncid, "z", NC_REAL, 1, &z_dimid, &z_varid));
    NC_CHECK(nc_def_var(ncid, "c", NC_REAL, 1, &fm_dimid, &c_varid));
    NC_CHECK(nc_def_var(ncid, "eigfn", NC_REAL, ndims, dimids, &efn_varid));

    nc_put_isRayl(ncid, eigfnmet->wtype);

    // 结束定义模式
    NC_CHECK(nc_enddef(ncid));

    nc_put_freq_freqmode(
        ncid, eigfnmet->nf, nfm, nmode, eigfnmet->freqs, eigfnmet->eigv, eigfnmet->modes,
        f_varid, cnum_varid, mode_varid, c_varid, -1, -1);
    NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, z_varid, eigfnmet->zs));

    size_t startp[ndims];
    size_t countp[ndims];
    startp[1] = 0;
    startp[2] = 0;
    countp[0] = 1;
    countp[1] = eigfnmet->nz;
    countp[2] = nw;

    real_t (*realimag_part)[nw] = GRT_SAFE_CALLOC(eigfnmet->nz, sizeof(real_t)*nw);

    size_t k = 0;
    for(size_t iw = 0; iw < eigfnmet->nf; ++iw){
        for(size_t ic = 0; ic < eigfnmet->eigv[iw].n; ++ic){
            memset(realimag_part, 0, sizeof(real_t)*eigfnmet->nz*nw);

            cplx_t (*fn)[4] = eigfnmet->eigfn[iw][ic].fn;

            // 将复数数据转为实部和虚部
            for(size_t iz = 0; iz < eigfnmet->nz; ++iz){
                for(int j = 0; j < ncols; ++j){
                    realimag_part[iz][2*j]     = creal(fn[iz][j]);
                    realimag_part[iz][2*j + 1] = cimag(fn[iz][j]);
                }
            }

            startp[0] = k;
            NC_CHECK(NC_FUNC_REAL(nc_put_vara)(ncid, efn_varid, startp, countp, realimag_part[0]));
            k++;
        }
    }

    // 关闭文件
    NC_CHECK(nc_close(ncid));

    GRT_SAFE_FREE_PTR(realimag_part);
}


/* 输出能量积分结果 */
void grt_output_energy_integrals(const char *filepath, EIGENFN_INFO *eigfnmet)
{
    int ncid, f_dimid, fm_dimid, e_dimid;
    const int ndims = 2;
    int dimids[ndims];
    int f_varid, mode_varid, eint_varid;
    int c_varid, cnum_varid;
    int ne = 2 * (GRT_EGYINTS_MAX + 1);  // + 1 为了验证项

    size_t nfm = count_nfreqmode(eigfnmet->eigv, eigfnmet->nf);
    size_t nmode = count_nmode(eigfnmet->eigv, eigfnmet->nf, eigfnmet->nmode);
    if(nfm == 0){
        GRTRaiseError("No eigenvalues were found, please check.");
    }

    // 创建 NC 文件
    NC_CHECK(nc_create(filepath, NC_CLOBBER, &ncid));

    nc_def_freq_freqmode(ncid, eigfnmet->nf, nfm, nmode, &f_dimid, &fm_dimid, &f_varid, &cnum_varid, &mode_varid);
    NC_CHECK(nc_def_dim(ncid, "e", ne, &e_dimid));

    dimids[0] = fm_dimid;
    dimids[1] = e_dimid;

    NC_CHECK(nc_def_var(ncid, "c", NC_REAL, 1, &fm_dimid, &c_varid));
    NC_CHECK(nc_def_var(ncid, "egyint", NC_REAL, ndims, dimids, &eint_varid));

    nc_put_isRayl(ncid, eigfnmet->wtype);

    // 结束定义模式
    NC_CHECK(nc_enddef(ncid));

    nc_put_freq_freqmode(
        ncid, eigfnmet->nf, nfm, nmode, eigfnmet->freqs, eigfnmet->eigv, eigfnmet->modes,
        f_varid, cnum_varid, mode_varid, c_varid, -1, -1);

    size_t startp[ndims];
    size_t countp[ndims];
    startp[1] = 0;
    countp[1] = ne;

    real_t (*realimag_part)[ne] = GRT_SAFE_CALLOC(nmode, sizeof(real_t)*ne);

    size_t k = 0;
    for(size_t iw = 0; iw < eigfnmet->nf; ++iw){
        size_t n = eigfnmet->eigv[iw].n;
        real_t omega = PI2*eigfnmet->freqs[iw];
        real_t *c_roots = eigfnmet->eigv[iw].c_roots;

        memset(realimag_part, 0, sizeof(real_t)*nmode*ne);
        for(size_t ic = 0; ic < n; ++ic){
            cplx_t *egyint = eigfnmet->eigfn[iw][ic].egyint;

            for(int j=0; j < GRT_EGYINTS_MAX; ++j){
                realimag_part[ic][2*j]     = creal(egyint[j]);
                realimag_part[ic][2*j + 1] = cimag(egyint[j]);
            }

            // 加上验证项
            cplx_t res=-12345.0;
            real_t kk = omega/c_roots[ic];
            res = GRT_SQUARE(omega) * egyint[0] - kk*kk*egyint[1] + kk*egyint[2] - egyint[3];
            realimag_part[ic][ne-2] = creal(res);
            realimag_part[ic][ne-1] = cimag(res);
        }

        startp[0] = k;
        countp[0] = n;
        NC_CHECK(NC_FUNC_REAL(nc_put_vara)(ncid, eint_varid, startp, countp, realimag_part[0]));
        k += n;
    }

    // 关闭文件
    NC_CHECK(nc_close(ncid));

    GRT_SAFE_FREE_PTR(realimag_part);
}


void grt_output_sensitivity(const char *filepath, const char *char_uc, EIGENFN_INFO *eigfnmet)
{
    int ncid, f_dimid, fm_dimid, z_dimid, k_dimid;
    const int ndims = 3;
    int dimids[ndims];
    int f_varid, mode_varid, z_varid, sens_varid;
    int cu_varid, cnum_varid;
    int nk = GRT_SNSTVTY_MAX;  // 敏感核仅取实部

    size_t nfm = count_nfreqmode(eigfnmet->eigv, eigfnmet->nf);
    size_t nmode = count_nmode(eigfnmet->eigv, eigfnmet->nf, eigfnmet->nmode);
    if(nfm == 0){
        GRTRaiseError("No eigenvalues were found, please check.");
    }

    // 创建 NC 文件
    NC_CHECK(nc_create(filepath, NC_CLOBBER, &ncid));

    nc_def_freq_freqmode(ncid, eigfnmet->nf, nfm, nmode, &f_dimid, &fm_dimid, &f_varid, &cnum_varid, &mode_varid);
    NC_CHECK(nc_def_dim(ncid, "z", eigfnmet->cpar_nz, &z_dimid));
    NC_CHECK(nc_def_dim(ncid, "k", nk, &k_dimid));

    dimids[0] = fm_dimid;
    dimids[1] = z_dimid;
    dimids[2] = k_dimid;

    NC_CHECK(nc_def_var(ncid, "z", NC_REAL, 1, &z_dimid, &z_varid));
    NC_CHECK(nc_def_var(ncid, char_uc, NC_REAL, 1, &fm_dimid, &cu_varid));

    char *sname = NULL;
    GRT_SAFE_ASPRINTF(&sname, "%ssens", char_uc);
    NC_CHECK(nc_def_var(ncid, sname, NC_REAL, ndims, dimids, &sens_varid));
    GRT_SAFE_FREE_PTR(sname);

    nc_put_isRayl(ncid, eigfnmet->wtype);

    // 结束定义模式
    NC_CHECK(nc_enddef(ncid));

    int u_varid = -1, c_varid = -1;
    if(strcmp(char_uc, "c") == 0){
        c_varid = cu_varid;
    } else if(strcmp(char_uc, "u") == 0){
        u_varid = cu_varid;
    } else {
        GRTRaiseError("Wrong execution.");
    }
    nc_put_freq_freqmode(
        ncid, eigfnmet->nf, nfm, nmode, eigfnmet->freqs, eigfnmet->eigv, eigfnmet->modes,
        f_varid, cnum_varid, mode_varid, c_varid, u_varid, -1);
    NC_CHECK(NC_FUNC_REAL(nc_put_var)(ncid, z_varid, eigfnmet->cpar_zs));

    size_t startp[ndims];
    size_t countp[ndims];
    startp[1] = 0;
    startp[2] = 0;
    countp[0] = 1;
    countp[1] = eigfnmet->cpar_nz;
    countp[2] = nk;

    real_t (*real_part)[nk] = GRT_SAFE_CALLOC(eigfnmet->cpar_nz, sizeof(real_t)*nk);

    size_t ifm = 0;
    for(size_t iw = 0; iw < eigfnmet->nf; ++iw){
        for(size_t ic = 0; ic < eigfnmet->eigv[iw].n; ++ic){
            memset(real_part, 0, sizeof(real_t)*eigfnmet->cpar_nz*nk);

            cplx_t (*cusens)[GRT_SNSTVTY_MAX] = NULL;
            if(strcmp(char_uc, "c") == 0){
                cusens = eigfnmet->eigfn[iw][ic].csens;
            } else {
                cusens = eigfnmet->eigfn[iw][ic].usens;
            }

            // 将复数数据转为实部
            for(size_t iz = 0; iz < eigfnmet->cpar_nz; ++iz){
                for(int j = 0; j < nk; ++j){
                    real_part[iz][j] = creal(cusens[iz][j]);
                }
            }

            startp[0] = ifm;
            NC_CHECK(NC_FUNC_REAL(nc_put_vara)(ncid, sens_varid, startp, countp, real_part[0]));
            ifm++;
        }
    }

    // 关闭文件
    NC_CHECK(nc_close(ncid));

    GRT_SAFE_FREE_PTR(real_part);
}


/** 读取相/群速度频散结果 */
void grt_read_dispersion(
    const char *filepath, EIGENV_INFO *eigmet, MODEL1D **pt_mod1d)
{
    int ncid;
    int f_dimid, fm_dimid;
    int f_varid, mode_varid;
    int c_varid, u_varid, ciref_varid, cnum_varid;

    // 打开 NC 文件
    GRTCheckFileExist(filepath);
    NC_CHECK(nc_open(filepath, NC_NOWRITE, &ncid));

    // 根据是否有变量 u 来判断这个文件记录的是群速度还是相速度
    bool isGroup = false;
    {
        int ret = nc_inq_varid(ncid, "u", &u_varid);
        if(ret == NC_NOERR){
            isGroup = true;
        } else if(ret == NC_ENOTVAR) {
            isGroup = false;
        }
        else {
            NC_CHECK(ret);
        }
    }

    // 在相速度文件中读取模型名和模型数组
    if(! isGroup){
        int layer_dimid, param_dimid, model_varid;
        size_t nlayer = 0, nparam = 0;
        if(nc_inq_dimid(ncid, "layer", &layer_dimid) != NC_NOERR ||
           nc_inq_dimid(ncid, "model_param", &param_dimid) != NC_NOERR){
            GRTRaiseError(
                "Invalid dispersion nc \"%s\": missing model dimensions "
                "(layer, model_param).", filepath);
        }
        NC_CHECK(nc_inq_dimlen(ncid, layer_dimid, &nlayer));
        NC_CHECK(nc_inq_dimlen(ncid, param_dimid, &nparam));
        if(nlayer == 0 || nparam != GRT_MODARR_NCOL){
            GRTRaiseError(
                "Invalid dispersion nc \"%s\": layer=%zu, model_param=%zu "
                "(expect layer>0, model_param=%d).",
                filepath, nlayer, nparam, GRT_MODARR_NCOL);
        }
        NC_CHECK(nc_inq_varid(ncid, "model", &model_varid));
        real_t (*modarr)[GRT_MODARR_NCOL] = GRT_SAFE_MALLOC(
            sizeof(real_t) * GRT_MODARR_NCOL * nlayer);
        NC_CHECK(NC_FUNC_REAL(nc_get_var)(ncid, model_varid, (real_t *)modarr));

        size_t m_len = 0;
        NC_CHECK(nc_inq_attlen(ncid, NC_GLOBAL, "modelname", &m_len));
        char *modelname = GRT_SAFE_CALLOC(m_len+1, sizeof(char));
        NC_CHECK(nc_get_att_text(ncid, NC_GLOBAL, "modelname", modelname));
        modelname[m_len] = '\0';

        if(pt_mod1d != NULL){
            *pt_mod1d = grt_read_mod1d_from_modarr(
                nlayer, modarr, modelname, -1.0, -1.0, true);
            int topbound = GRT_BOUND_FREE, botbound = GRT_BOUND_HALFSPACE;
            int status = nc_get_att_int(ncid, NC_GLOBAL, "topbound", &topbound);
            if(status != NC_ENOTATT){
                NC_CHECK(status);
            }
            status = nc_get_att_int(ncid, NC_GLOBAL, "botbound", &botbound);
            if(status != NC_ENOTATT){
                NC_CHECK(status);
            }
            (*pt_mod1d)->topbound = topbound;
            (*pt_mod1d)->botbound = botbound;
        }
        GRT_SAFE_FREE_PTR(modelname);
        GRT_SAFE_FREE_PTR(modarr);
    } else {
        // 群速度文件不含内嵌模型
        if(pt_mod1d != NULL){
            GRTRaiseError(
                "Group-velocity nc \"%s\" has no embedded model; use a phase-velocity file.",
                filepath);
        }
    }

    // 旧文件没有搜索范围属性，保留零初始化，半空间模型仍可自动确定范围
    int range_status = NC_FUNC_REAL(nc_get_att)(ncid, NC_GLOBAL, "cmin", &eigmet->cmin);
    if(range_status != NC_ENOTATT){
        NC_CHECK(range_status);
    }
    range_status = NC_FUNC_REAL(nc_get_att)(ncid, NC_GLOBAL, "cmax", &eigmet->cmax);
    if(range_status != NC_ENOTATT){
        NC_CHECK(range_status);
    }
    // Rayleigh or Love
    {
        int isRayl_int = 0;
        NC_CHECK(NC_FUNC_INT(nc_get_att)(ncid, NC_GLOBAL, "isRayl", &isRayl_int));
        eigmet->wtype = (isRayl_int)? GRT_DISPERSION_RAYL : GRT_DISPERSION_LOVE;
    }

    // 读取 freq / freqmode / mode 维
    int n_dimid;
    size_t nfm = 0, nmode = 0;
    NC_CHECK(nc_inq_dimid(ncid, "freq", &f_dimid));
    NC_CHECK(nc_inq_dimlen(ncid, f_dimid, &eigmet->nf));
    NC_CHECK(nc_inq_dimid(ncid, "freqmode", &fm_dimid));
    NC_CHECK(nc_inq_dimlen(ncid, fm_dimid, &nfm));
    NC_CHECK(nc_inq_dimid(ncid, "mode", &n_dimid));
    NC_CHECK(nc_inq_dimlen(ncid, n_dimid, &nmode));
    if(nmode == 0){
        GRTRaiseError("Invalid dispersion nc \"%s\": empty mode dimension.", filepath);
    }

    eigmet->freqs = GRT_SAFE_CALLOC(eigmet->nf, sizeof(real_t));
    NC_CHECK(nc_inq_varid(ncid, "freq", &f_varid));
    NC_CHECK(NC_FUNC_REAL(nc_get_var)(ncid, f_varid, eigmet->freqs));

    int *cnum = GRT_SAFE_CALLOC(eigmet->nf, sizeof(int));
    NC_CHECK(nc_inq_varid(ncid, "cnum", &cnum_varid));
    NC_CHECK(NC_FUNC_INT(nc_get_var)(ncid, cnum_varid, cnum));

    size_t nfm_expect = 0;
    int cnum_max = 0;
    for(size_t iw = 0; iw < eigmet->nf; ++iw){
        if(cnum[iw] < 0){
            GRTRaiseError("Invalid dispersion nc \"%s\": cnum[%zu]=%d.", filepath, iw, cnum[iw]);
        }
        nfm_expect += (size_t)cnum[iw];
        if(cnum[iw] > cnum_max) cnum_max = cnum[iw];
    }
    if(nfm_expect != nfm){
        GRTRaiseError(
            "Invalid dispersion nc \"%s\": sum(cnum)=%zu but freqmode=%zu.",
            filepath, nfm_expect, nfm);
    }
    if((size_t)cnum_max > nmode){
        GRTRaiseError(
            "Invalid dispersion nc \"%s\": max(cnum)=%d exceeds mode dimension %zu.",
            filepath, cnum_max, nmode);
    }

    int *mode_vals = GRT_SAFE_CALLOC(nmode, sizeof(int));
    real_t *c_flat = GRT_SAFE_CALLOC(nfm, sizeof(real_t));
    real_t *u_flat = isGroup ? GRT_SAFE_CALLOC(nfm, sizeof(real_t)) : NULL;
    int *ciref_flat = NULL;

    NC_CHECK(nc_inq_varid(ncid, "mode", &mode_varid));
    NC_CHECK(NC_FUNC_INT(nc_get_var)(ncid, mode_varid, mode_vals));
    NC_CHECK(nc_inq_varid(ncid, "c", &c_varid));
    NC_CHECK(NC_FUNC_REAL(nc_get_var)(ncid, c_varid, c_flat));
    if(isGroup){
        NC_CHECK(nc_inq_varid(ncid, "u", &u_varid));
        NC_CHECK(NC_FUNC_REAL(nc_get_var)(ncid, u_varid, u_flat));
    } else {
        int ret = nc_inq_varid(ncid, "ciref", &ciref_varid);
        if(ret == NC_NOERR){
            ciref_flat = GRT_SAFE_CALLOC(nfm, sizeof(int));
            NC_CHECK(NC_FUNC_INT(nc_get_var)(ncid, ciref_varid, ciref_flat));
        } else if(ret != NC_ENOTVAR){
            NC_CHECK(ret);
        }
    }
    eigmet->build_iref = ciref_flat != NULL;

    eigmet->eigv = GRT_SAFE_CALLOC(eigmet->nf, sizeof(EIGENV));

    // 按频率还原锯齿状频散；第 iw 频的阶为 mode[0 .. cnum[iw]-1]
    size_t k = 0;
    for(size_t iw = 0; iw < eigmet->nf; ++iw){
        eigmet->eigv[iw].n = (size_t)cnum[iw];
        eigmet->eigv[iw].c_roots = GRT_SAFE_CALLOC(cnum[iw], sizeof(real_t));
        eigmet->eigv[iw].u_roots = GRT_SAFE_CALLOC(cnum[iw], sizeof(real_t));
        if(ciref_flat != NULL){
            eigmet->eigv[iw].c_roots_iref = GRT_SAFE_CALLOC(cnum[iw], sizeof(size_t));
        }

        for(int ic = 0; ic < cnum[iw]; ++ic){
            eigmet->eigv[iw].c_roots[ic] = c_flat[k];
            if(isGroup){
                eigmet->eigv[iw].u_roots[ic] = u_flat[k];
            } else if(ciref_flat != NULL){
                eigmet->eigv[iw].c_roots_iref[ic] = (size_t)ciref_flat[k];
            }
            k++;
        }
    }

    eigmet->nmode = nmode;
    eigmet->modes = GRT_SAFE_CALLOC(nmode, sizeof(size_t));
    for(size_t i = 0; i < nmode; ++i){
        eigmet->modes[i] = (size_t)mode_vals[i];
    }

    // 关闭文件
    NC_CHECK(nc_close(ncid));

    GRT_SAFE_FREE_PTR(cnum);
    GRT_SAFE_FREE_PTR(mode_vals);
    GRT_SAFE_FREE_PTR(c_flat);
    GRT_SAFE_FREE_PTR(u_flat);
    GRT_SAFE_FREE_PTR(ciref_flat);
}
