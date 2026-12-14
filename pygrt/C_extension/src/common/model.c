/**
 * @file   model.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-07-24
 * 
 * MODEL1D 结构体的相关操作函数
 * 
 */

#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>

#include "grt/common/model.h"
#include "grt/common/attenuation.h"
#include "grt/common/util.h"

#include "grt/common/checkerror.h"


// 定义宏，方便写代码
#define __MODEL1D_FOR_EACH_ARRAY \
    X(Thk, real_t)\
    X(Dep, real_t)\
    X(Va, real_t)\
    X(Vb, real_t)\
    X(Rho, real_t)\
    X(Qa, real_t)\
    X(Qb, real_t)\
    X(Qainv, real_t)\
    X(Qbinv, real_t)\
    X(isLiquid, bool)

#define __MODEL1D_STATE_FOR_EACH_ARRAY \
    X(mu, cplx_t)\
    X(lambda, cplx_t)\
    X(delta, cplx_t)\
    X(atna, cplx_t)\
    X(atnb, cplx_t)\
    X(eta, cplx_t)\
    X(etb, cplx_t)\
    X(sa2, cplx_t)\
    X(sb2, cplx_t)\


static cplx_t select_vertical_root(const cplx_t omega, const cplx_t root)
{
    // 选择使垂向传播因子不增长的根
    return (creal(omega*root) < 0.0) ? -root : root;
}


static char *copy_modelname(const char *modelname)
{
    if(modelname == NULL || modelname[0] == '\0'){
        GRTRaiseError("modelname must be non-empty.");
    }

    char *copy = GRT_SAFE_MALLOC(strlen(modelname) + 1);
    strcpy(copy, modelname);
    return copy;
}

    
MODEL1D * grt_init_mod1d(size_t n, const char *modelname)
{
    MODEL1D *mod1d = GRT_SAFE_CALLOC(1, sizeof(MODEL1D));
    mod1d->n = n;
    mod1d->modelname = copy_modelname(modelname);

    #define X(P, T)  mod1d->P = GRT_SAFE_CALLOC(n, sizeof(T));
        __MODEL1D_FOR_EACH_ARRAY
    #undef X

    return mod1d;
}

void grt_set_mod1d_depths(MODEL1D *mod1d, real_t depsrc, real_t deprcv)
{
    mod1d->depsrc    = depsrc;
    mod1d->deprcv    = deprcv;
    mod1d->depgap    = fabs(depsrc - deprcv);
    mod1d->ircvup    = (depsrc >= deprcv);
}

MODEL1D * grt_copy_mod1d(const MODEL1D *mod1d1)
{
    MODEL1D *mod1d2 = GRT_SAFE_CALLOC(1, sizeof(MODEL1D));

    // 先直接赋值，实现浅拷贝
    *mod1d2 = *mod1d1;
    mod1d2->modelname = copy_modelname(mod1d1->modelname);

    // 对指针部分再重新申请内存并赋值，实现深拷贝
    size_t n = mod1d1->n;
    #define X(P, T)  \
        mod1d2->P = GRT_SAFE_CALLOC(n, sizeof(T));\
        memcpy(mod1d2->P, mod1d1->P, sizeof(T)*n);\

        __MODEL1D_FOR_EACH_ARRAY
    #undef X

    // 原始 modarr 不随虚拟层变化，需单独深拷贝
    mod1d2->modarr = NULL;
    mod1d2->nmodarr = 0;
    if(mod1d1->modarr != NULL && mod1d1->nmodarr > 0){
        mod1d2->modarr = GRT_SAFE_MALLOC(sizeof(real_t) * GRT_MODARR_NCOL * mod1d1->nmodarr);
        memcpy(mod1d2->modarr, mod1d1->modarr, sizeof(real_t) * GRT_MODARR_NCOL * mod1d1->nmodarr);
        mod1d2->nmodarr = mod1d1->nmodarr;
    }

    return mod1d2;
}

void grt_realloc_mod1d(MODEL1D *mod1d, size_t n)
{
    mod1d->n = n;

    #define X(P, T)  mod1d->P = GRT_SAFE_REALLOC(mod1d->P, n*sizeof(T));
        __MODEL1D_FOR_EACH_ARRAY
    #undef X
}

void grt_free_mod1d(MODEL1D *mod1d)
{
    if(mod1d == NULL) return;
    #define X(P, T)  GRT_SAFE_FREE_PTR(mod1d->P);
        __MODEL1D_FOR_EACH_ARRAY
    #undef X

    GRT_SAFE_FREE_PTR(mod1d->modelname);
    GRT_SAFE_FREE_PTR(mod1d->modarr);
    GRT_SAFE_FREE_PTR(mod1d);
}


real_t (* grt_read_modarr_from_file(
    const char *modelpath, size_t *nlayer,
    bool allowLiquid, bool warnIfQ))[GRT_MODARR_NCOL]
{
    GRTCheckFileExist(modelpath);

    // `command` 与程序内部保存命令记录的文件重名，不能作为模型名称
    if(strcmp(grt_get_basename(modelpath), "command") == 0){
        GRTRaiseError(
            "Due to internal program limitations, \"command\" cannot be used as a model name."
        );
    }

    if(nlayer == NULL){
        GRTRaiseError("nlayer is NULL.");
    }

    FILE *fp = GRTCheckOpenFile(modelpath, "r");

    const int ncols = GRT_MODARR_NCOL;
    const int ncols_noQ = GRT_MODARR_NCOL - 2;  // 不含 Qa, Qb
    size_t iline = 0;
    size_t nlay = 0;
    bool io_depth = false;
    bool hasQ = false;
    real_t (*modarr)[GRT_MODARR_NCOL] = NULL;
    real_t h, va, vb, rho, qa, qb;

    size_t len = 0;
    char *line = NULL;
    while(grt_getline(&line, &len, fp) != -1){
        iline++;
        if(grt_is_comment_or_empty_line(line)) continue;

        h = va = vb = rho = qa = qb = 0.0;
        int nscan = sscanf(line, "%lf %lf %lf %lf %lf %lf\n", &h, &va, &vb, &rho, &qa, &qb);
        if(ncols != nscan && ncols_noQ != nscan){
            GRTRaiseError("Model file read error in line %zu.\n", iline);
        }
        if(nscan == ncols){
            hasQ = true;
        }

        // 首行首列为 0 时，首列表示层顶深度而非厚度
        if(nlay == 0 && h == 0.0){
            io_depth = true;
        }

        if(va <= 0.0 || rho <= 0.0 || (ncols == nscan && (qa <= 0.0 || qb <= 0.0))){
            GRTRaiseError("In model file, line %zu, nonpositive value is not supported.\n", iline);
        }
        if(vb < 0.0){
            GRTRaiseError("In model file, line %zu, negative Vs is not supported.\n", iline);
        }
        if(!allowLiquid && vb == 0.0){
            GRTRaiseError("In model file, line %zu, Vs==0.0 is not supported.\n", iline);
        }

        modarr = GRT_SAFE_REALLOC(
            modarr, sizeof(real_t) * GRT_MODARR_NCOL * (nlay + 1));
        modarr[nlay][0] = h;
        modarr[nlay][1] = va;
        modarr[nlay][2] = vb;
        modarr[nlay][3] = rho;
        modarr[nlay][4] = qa;
        modarr[nlay][5] = qb;
        nlay++;
    }
    fclose(fp);
    GRT_SAFE_FREE_PTR(line);

    if(iline == 0 || modarr == NULL){
        GRTRaiseError("Model file %s read error.\n", modelpath);
    }

    // 深度列转为厚度（末层首列保持原值，查层时末层视为半空间）
    if(io_depth){
        for(size_t i = 1; i < nlay; ++i){
            real_t tmp = modarr[i][0] - modarr[i - 1][0];
            if(tmp < 0.0){
                GRTRaiseError("In model file, negative thickness found in layer %zu.\n", i);
            }
            modarr[i - 1][0] = tmp;
        }
    }

    if(hasQ && warnIfQ){
        GRTRaiseWarning(
            "Model file \"%s\" contains Q values, but this module does not support attenuation; "
            "Q values will be ignored.", modelpath);
    }

    *nlayer = nlay;
    return modarr;
}

void grt_write_modarr_to_file(
    const char *filepath, size_t nlayer, const real_t (*modarr)[GRT_MODARR_NCOL])
{
    if(filepath == NULL || nlayer == 0 || modarr == NULL){
        GRTRaiseError("Invalid arguments to write model file.");
    }

    // Qa/Qb 非正则按四列写出，与读入时允许省略 Q 列一致
    bool writeQ = true;
    for(size_t i = 0; i < nlayer; ++i){
        if(modarr[i][4] <= 0.0 || modarr[i][5] <= 0.0){
            writeQ = false;
            break;
        }
    }

    FILE *fp = GRTCheckOpenFile(filepath, "w");
    for(size_t i = 0; i < nlayer; ++i){
        if(writeQ){
            fprintf(fp, "%g %g %g %g %g %g\n",
                modarr[i][0], modarr[i][1], modarr[i][2],
                modarr[i][3], modarr[i][4], modarr[i][5]);
        } else {
            fprintf(fp, "%g %g %g %g\n",
                modarr[i][0], modarr[i][1], modarr[i][2], modarr[i][3]);
        }
    }
    fclose(fp);
}

void grt_modarr_medium_at_depth(
    size_t nlayer, const real_t (*modarr)[GRT_MODARR_NCOL],
    real_t depth, real_t *va, real_t *vb, real_t *rho)
{
    if(nlayer == 0 || modarr == NULL){
        GRTRaiseError("modarr is empty.");
    }
    if(depth < 0.0){
        GRTRaiseError("Negative depth %.6g is not supported.", depth);
    }

    real_t top = 0.0;
    size_t i = 0;
    for(; i + 1 < nlayer; ++i){
        real_t bot = top + modarr[i][0];
        if(depth <= bot) break;  // 恰在界面取上层
        top = bot;
    }
    if(va  != NULL) *va  = modarr[i][1];
    if(vb  != NULL) *vb  = modarr[i][2];
    if(rho != NULL) *rho = modarr[i][3];
}

MODEL1D * grt_read_mod1d_from_modarr(
    size_t nlayer, const real_t (*modarr)[GRT_MODARR_NCOL],
    const char *modelname, real_t depsrc, real_t deprcv, bool allowLiquid)
{
    if(depsrc * deprcv < 0.0){
        GRTRaiseError("depsrc and deprcv should have the same sign.");
    }
    if(nlayer == 0 || modarr == NULL){
        GRTRaiseError("modarr is empty.");
    }

    // 拷贝后再改末层厚度，避免改动调用方数组
    real_t (*modarr_work)[GRT_MODARR_NCOL] = GRT_SAFE_MALLOC(sizeof(real_t) * GRT_MODARR_NCOL * nlayer);
    memcpy(modarr_work, modarr, sizeof(real_t) * GRT_MODARR_NCOL * nlayer);

    for(size_t i = 0; i < nlayer; ++i){
        if(modarr_work[i][1] <= 0.0 || modarr_work[i][3] <= 0.0){
            GRTRaiseError("In model layer %zu, nonpositive Vp or density is not supported.\n", i+1);
        }
        if(modarr_work[i][2] < 0.0){
            GRTRaiseError("In model layer %zu, negative Vs is not supported.\n", i+1);
        }
        if(!allowLiquid && modarr_work[i][2] == 0.0){
            GRTRaiseError("In model layer %zu, Vs==0.0 is not supported.\n", i+1);
        }
    }

    MODEL1D *mod1d = grt_init_mod1d(1, modelname);
    mod1d->io_depth = false;  // 已在 read_modarr 中转为厚度
    grt_set_mod1d_depths(mod1d, depsrc, deprcv);

    real_t h, va, vb, rho, qa, qb;
    size_t isrc=0, ircv=0;
    size_t *pmin_idx, *pmax_idx, *pimg_idx;
    real_t depth = 0.0, depmin, depmax, depimg;
    if(mod1d->ircvup){
        pmin_idx = &ircv;
        pmax_idx = &isrc;
        depmin = deprcv;
        depmax = depsrc;
    } else {
        pmin_idx = &isrc;
        pmax_idx = &ircv;
        depmin = depsrc;
        depmax = deprcv;
    }
    depimg = depmin;
    pimg_idx = pmin_idx;

    // 对最后一层的厚度做特殊处理
    modarr_work[nlayer-1][0] = depmax + 1e30; // 保证够厚即可，用于下面定义虚拟层，实际计算不会用到最后一层厚度

    size_t nlay0 = nlayer;
    size_t nlay = 0;
    for(size_t i=0; i<nlay0; ++i){
        h = modarr_work[i][0];
        va = modarr_work[i][1];
        vb = modarr_work[i][2];
        rho = modarr_work[i][3];
        qa = modarr_work[i][4];
        qb = modarr_work[i][5];

        // 允许最后一层厚度为任意值
        if(h <= 0.0 && i < nlay0-1 ) {
            GRTRaiseError(
                "In line %zu, nonpositive thickness (except last layer) "
                "is not supported.\n", i+1);
        }

        // 划分震源层和接收层
        for(int k=0; k<2; ++k){
            // 这里的判断设计使得 min(isrc, ircv) >= 1，即不可能为 0 层
            // 这里不能改，否则会影响后续计算 R/T 矩阵的循环
            if(*pimg_idx == 0 && depth+h >= depimg && depsrc >= 0.0 && deprcv >= 0.0){
                grt_realloc_mod1d(mod1d, nlay+1);
                mod1d->Thk[nlay] = depimg - depth;
                mod1d->Va[nlay] = va;
                mod1d->Vb[nlay] = vb;
                mod1d->Rho[nlay] = rho;
                mod1d->Qa[nlay] = qa;
                mod1d->Qb[nlay] = qb;
                mod1d->Qainv[nlay] = (qa > 0.0)? 1.0/qa : 0.0;
                mod1d->Qbinv[nlay] = (qb > 0.0)? 1.0/qb : 0.0;
                h = h - (depimg - depth);

                depth += depimg - depth;
                nlay++;

                depimg = depmax;
                *pimg_idx = nlay;
                pimg_idx = pmax_idx;
            }
        }
        

        grt_realloc_mod1d(mod1d, nlay+1);
        mod1d->Thk[nlay] = h;
        mod1d->Va[nlay] = va;
        mod1d->Vb[nlay] = vb;
        mod1d->Rho[nlay] = rho;
        mod1d->Qa[nlay] = qa;
        mod1d->Qb[nlay] = qb;
        mod1d->Qainv[nlay] = (qa > 0.0)? 1.0/qa : 0.0;
        mod1d->Qbinv[nlay] = (qb > 0.0)? 1.0/qb : 0.0;
        depth += h;
        nlay++;
    }

    mod1d->isrc = (depsrc >= 0.0)? isrc : nlay; // 使用明显越界的索引，表明没有插入震源层或台站层
    mod1d->ircv = (deprcv >= 0.0)? ircv : nlay;
    mod1d->n = nlay;
    mod1d->srcrcv_isInserted = (depsrc >= 0.0 && deprcv >= 0.0)? true : false;

    // 海水模型允许多层海水，但进入固体后不能再出现液体
    mod1d->isOcean = (mod1d->Vb[0] == 0.0 && mod1d->Vb[nlay-1] > 0.0);
    for(size_t i = 0; i < mod1d->n; ++i){
        mod1d->isLiquid[i] = (mod1d->Vb[i] == 0.0);
        mod1d->hasLiquid |= mod1d->isLiquid[i];
        if(i > 0 && !mod1d->isLiquid[i-1] && mod1d->isLiquid[i]){
            mod1d->isOcean = false;
        }
    }
    grt_get_mod1d_vmin_vmax(mod1d, &mod1d->minV, &mod1d->maxV);

    // 检查，接收点不能位于液-液、固-液界面
    if(ircv < nlay-1 && mod1d->Thk[ircv] == 0.0 && mod1d->Vb[ircv]*mod1d->Vb[ircv+1] == 0.0){
        GRTRaiseError( 
            "The receiver is located on the interface where there is liquid on one side. "
            "Due to the discontinuity of the tangential displacement on this interface, "
            "to reduce ambiguity, you should add a small offset to the receiver depth, "
            "thereby explicitly placing it within a specific layer. \n");
    }

    // 检查 --> 源点不能位于液-液、固-液界面
    if(isrc < nlay-1 && mod1d->Thk[isrc] == 0.0 && mod1d->Vb[isrc]*mod1d->Vb[isrc+1] == 0.0){
        GRTRaiseError(
            "The source is located on the interface where there is liquid on one side. "
            "Due to the discontinuity of the tangential displacement on this interface, "
            "to reduce ambiguity, you should add a small offset to the source depth, "
            "thereby explicitly placing it within a specific layer. \n");
    }

    // 将每层顶界面深度写入数组
    depth = 0.0;
    for(size_t iz=0; iz<mod1d->n; ++iz){
        mod1d->Dep[iz] = depth;
        depth += mod1d->Thk[iz];
    }

    GRT_SAFE_FREE_PTR(modarr_work);

    // 保存未做层插入的原始矩阵
    mod1d->modarr = GRT_SAFE_CALLOC(nlayer, sizeof(real_t) * GRT_MODARR_NCOL);
    memcpy(mod1d->modarr, modarr, sizeof(real_t) * GRT_MODARR_NCOL * nlayer);
    mod1d->nmodarr = nlayer;

    // 设置一个默认边界条件
    mod1d->topbound = GRT_BOUND_FREE;
    mod1d->botbound = GRT_BOUND_HALFSPACE;

    return mod1d;
}

MODEL1D * grt_read_mod1d_from_file(
    const char *modelpath, real_t depsrc, real_t deprcv,
    bool allowLiquid, bool warnIfQ)
{
    size_t nlay = 0;
    real_t (*modarr)[GRT_MODARR_NCOL] = grt_read_modarr_from_file(
        modelpath, &nlay, allowLiquid, warnIfQ);
    MODEL1D *mod1d = grt_read_mod1d_from_modarr(
        nlay, modarr, grt_get_basename(modelpath), depsrc, deprcv, allowLiquid);
    GRT_SAFE_FREE_PTR(modarr);
    return mod1d;
}


void grt_set_mod1d_boundary(MODEL1D *mod1d, GRT_BOUND_TYPE topbound, GRT_BOUND_TYPE botbound)
{
    mod1d->topbound = topbound;
    mod1d->botbound = botbound;

    size_t n = mod1d->n;
    bool atBottom = mod1d->isrc+1 >= n || mod1d->ircv+1 >= n;
    if (atBottom && botbound != GRT_BOUND_HALFSPACE){
        GRTRaiseError(
            "When source/recevier is at the bottom, the bottom layer must be a halfspace. "
            "Please check your boundary condition setting."
        );
    }
}


// =====================================================================================================================
// =====================================================================================================================

MODEL1D_STATE * grt_init_mod1d_state(MODEL1D *mod1d)
{
    MODEL1D_STATE *mstat = GRT_SAFE_CALLOC(1, sizeof(MODEL1D_STATE));
    size_t n = mod1d->n;
    mstat->mod1d = mod1d;

    #define X(P, T)  mstat->P = GRT_SAFE_CALLOC(n, sizeof(T));
        __MODEL1D_STATE_FOR_EACH_ARRAY
    #undef X

    return mstat;
}


MODEL1D_STATE * grt_copy_mod1d_state(const MODEL1D_STATE *mstat1)
{
    MODEL1D_STATE *mstat2 = GRT_SAFE_CALLOC(1, sizeof(MODEL1D_STATE));

    // 先直接赋值，实现浅拷贝
    *mstat2 = *mstat1;

    // 对指针部分再重新申请内存并赋值，实现深拷贝
    size_t n = mstat1->mod1d->n;
    #define X(P, T)  \
        mstat2->P = GRT_SAFE_CALLOC(n, sizeof(T));\
        memcpy(mstat2->P, mstat1->P, sizeof(T)*n);\

        __MODEL1D_STATE_FOR_EACH_ARRAY
    #undef X

    // 注意！这里没有对 mstat1->mod1d 进行深拷贝，因为始终视作其中为常量，不做变动

    return mstat2;
}


void grt_update_mod1d_state_omega(MODEL1D_STATE *mstat, const cplx_t omega, const bool isElastic)
{
    mstat->omega = omega;

    MODEL1D *mod1d = mstat->mod1d;
    for(size_t i = 0; i < mod1d->n; ++i){
        cplx_t atna = 1.0, atnb = 1.0;
        if(!isElastic){
            if(mod1d->Qainv[i] > 0.0){
                atna = grt_attenuation_law(mod1d->Qainv[i], mod1d->omgref, omega);
            }
            if(mod1d->Qbinv[i] > 0.0){
                atnb = grt_attenuation_law(mod1d->Qbinv[i], mod1d->omgref, omega);
            }
        }
        mstat->atna[i] = atna;
        mstat->atnb[i] = atnb;
        
        // 介质慢度只与频率相关，供所有水平波数复用
        cplx_t va2 = GRT_SQUARE(mod1d->Va[i]*atna);
        cplx_t vb2 = GRT_SQUARE(mod1d->Vb[i]*atnb);
        mstat->sa2[i] = 1.0 / va2;
        mstat->sb2[i] = mod1d->isLiquid[i] ? 0.0 : 1.0 / vb2;
        mstat->mu[i] = vb2 * mod1d->Rho[i];
        mstat->lambda[i] = va2 * mod1d->Rho[i] - 2*mstat->mu[i];
        mstat->delta[i] = (mstat->lambda[i] + mstat->mu[i]) / (mstat->lambda[i] + 3.0*mstat->mu[i]);
    }
}


void grt_update_mod1d_state_k(MODEL1D_STATE *mstat, const cplx_t k)
{
    MODEL1D *mod1d = mstat->mod1d;
    mstat->k = k;
    if(mstat->omega == 0.0){
        GRTRaiseError("Computing horizontal slowness requires a nonzero angular frequency.");
    }
    mstat->c_phase = (k == 0.0) ? 0.0 : mstat->omega / k;
    mstat->p = k / mstat->omega;
    mstat->p2 = mstat->p * mstat->p;

    // 垂向传播因子分别为 exp(-omega*eta*h) 和 exp(-omega*etb*h)，复频率下按整个乘积选根
    for(size_t i = 0; i < mod1d->n; ++i){
        if(mod1d->srcrcv_isInserted && ((i == mod1d->isrc) || (i == mod1d->ircv))){
            mstat->eta[i] = mstat->eta[i-1];
            mstat->etb[i] = mstat->etb[i-1];
            continue;
        }
        mstat->eta[i] = select_vertical_root(mstat->omega, sqrt(mstat->p2 - mstat->sa2[i]));
        if(mod1d->isLiquid[i]){
            mstat->etb[i] = mstat->p;
        } else {
            mstat->etb[i] = select_vertical_root(mstat->omega, sqrt(mstat->p2 - mstat->sb2[i]));
        }
    }
}

void grt_free_mod1d_state(MODEL1D_STATE *mstat)
{
    #define X(P, T)  GRT_SAFE_FREE_PTR(mstat->P);
        __MODEL1D_STATE_FOR_EACH_ARRAY
    #undef X

    GRT_SAFE_FREE_PTR(mstat);
}


// =====================================================================================================================
// =====================================================================================================================

void grt_print_mod1d(const MODEL1D *mod1d)
{
    // 模拟表格，打印速度
    // 每列字符宽度
    // [isrc/ircv] [h(km)] [Vp(km/s)] [Vs(km/s)] [Rho(g/cm^3)] [Qp] [Qs]
    const int ncols = 7;
    const int nlens[] = {13, 12, 13, 13, 16, 13, 13};
    int Nlen=0;
    for(int ic=0; ic<ncols; ++ic){
        Nlen += nlens[ic]; 
    }
    // 定义分割线
    char splitline[Nlen+2];
    {
        int n=0;
        for(int ic=0; ic<ncols; ++ic){
            splitline[n] = '+';
            for(int i=1; i<nlens[ic]; ++i){
                splitline[n + i] = '-';
            }
            n += nlens[ic];
        }
        splitline[Nlen] = '+';
        splitline[Nlen+1] = '\0';
    }
    printf("\n%s\n", splitline);

    // 打印题头
    printf("| %-*s ", nlens[0]-3, " ");
    printf("| %-*s ", nlens[1]-3, "H(km)");
    printf("| %-*s ", nlens[2]-3, "Vp(km/s)");
    printf("| %-*s ", nlens[3]-3, "Vs(km/s)");
    printf("| %-*s ", nlens[4]-3, "Rho(g/cm^3)");
    printf("| %-*s ", nlens[5]-3, "Qp");
    printf("| %-*s ", nlens[6]-3, "Qs");
    printf("|\n");
    printf("%s\n", splitline);


    char indexstr[nlens[0]-2+10];  // +10 以防止 -Wformat-truncation= 警告
    for(size_t i=0; i<mod1d->n; ++i){
        if(i==mod1d->isrc){
            snprintf(indexstr, sizeof(indexstr), "%zu [src]", i+1);
        } else if(i==mod1d->ircv){
            snprintf(indexstr, sizeof(indexstr), "%zu [rcv]", i+1);
        } else {
            snprintf(indexstr, sizeof(indexstr), "%zu      ", i+1);
        }

        printf("| %*s ", nlens[0]-3, indexstr);

        if(i < mod1d->n-1){
            printf("| %-*.2f ", nlens[1]-3, mod1d->Thk[i]);
        } else {
            printf("| %-*s ", nlens[1]-3, "Inf");
        }
        
        printf("| %-*.2f ", nlens[2]-3, mod1d->Va[i]);
        printf("| %-*.2f ", nlens[3]-3, mod1d->Vb[i]);
        printf("| %-*.2f ", nlens[4]-3, mod1d->Rho[i]);
        printf("| %-*.2e ", nlens[5]-3, mod1d->Qa[i]);
        printf("| %-*.2e ", nlens[6]-3, mod1d->Qb[i]);
        printf("|\n");
    }
    printf("%s\n", splitline);
    printf("\n");
}



bool grt_check_vel_in_mod(const MODEL1D *mod1d, const real_t vel, const real_t tol)
{
    // 浮点数比较，检查是否存在该速度值
    for(size_t i=0; i<mod1d->n; ++i){
        if(fabs(vel - mod1d->Va[i])<tol || fabs(vel - mod1d->Vb[i])<tol)  return true;
    }
    return false;
}


void grt_get_mod1d_vmin_vmax(const MODEL1D *mod1d, real_t *vmin, real_t *vmax)
{
    *vmin = 9.0e30;
    *vmax = 0.0;
    const real_t *Va = mod1d->Va;
    const real_t *Vb = mod1d->Vb;
    for(size_t i=0; i<mod1d->n; ++i){
        if(Va[i] < *vmin) *vmin = Va[i];
        if(Va[i] > *vmax) *vmax = Va[i];
        if(Vb[i] < *vmin && Vb[i] > 0.0) *vmin = Vb[i];
        if(Vb[i] > *vmax && Vb[i] > 0.0) *vmax = Vb[i];
    }
}
