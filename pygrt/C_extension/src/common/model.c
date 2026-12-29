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

        if(va <= 0.0 || rho <= 0.0){
            GRTRaiseError("In model file, line %zu, Vp and density must be positive.\n", iline);
        }
        if(ncols == nscan && !grt_valid_model_q(vb, qa, qb)){
            GRTRaiseError("In model file, line %zu, Qp and Qs must be positive, except that Qs may be zero for Vs = 0.\n", iline);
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

    // 液体层 Qs 为零时仍保留 Q 列
    bool writeQ = true;
    for(size_t i = 0; i < nlayer; ++i){
        if(!grt_valid_model_q(modarr[i][2], modarr[i][4], modarr[i][5])){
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

    // 只在原始模型的物理界面上检查液体，避免将同深源台间的零厚度虚拟层误判为界面
    real_t interface_depth = 0.0;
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
        if(i > 0 && (modarr_work[i-1][2] == 0.0 || modarr_work[i][2] == 0.0)){
            bool receiver_on_interface = GRT_SAME_DEPTH(deprcv, interface_depth);
            if(receiver_on_interface || GRT_SAME_DEPTH(depsrc, interface_depth)){
                GRTRaiseError(
                    "The %s is located on the interface where there is liquid on one side. "
                    "Due to the discontinuity of the tangential displacement on this interface, "
                    "please add a small depth offset to place it within a specific layer.\n",
                    receiver_on_interface ? "receiver" : "source");
            }
        }
        interface_depth += modarr_work[i][0];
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
                // 源台恰在层底时，舍入误差可能使剩余厚度为负，导致同深的第二个虚拟界面落入下一层
                h = fmax(0.0, h - (depimg - depth));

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
    mstat->mod1d = mod1d;
    mstat->layers = GRT_SAFE_CALLOC(mod1d->n, sizeof(*mstat->layers));
    return mstat;
}


MODEL1D_STATE * grt_copy_mod1d_state(const MODEL1D_STATE *mstat1)
{
    MODEL1D_STATE *mstat2 = GRT_SAFE_MALLOC(sizeof(*mstat2));
    *mstat2 = *mstat1;

    // 原始模型只读共享，逐层状态由各线程独立更新
    size_t bytes = mstat1->mod1d->n*sizeof(*mstat1->layers);
    mstat2->layers = GRT_SAFE_MALLOC(bytes);
    memcpy(mstat2->layers, mstat1->layers, bytes);
    return mstat2;
}


void grt_update_mod1d_state_omega(MODEL1D_STATE *mstat, const cplx_t omega, const bool isElastic)
{
    mstat->omega = omega;
    cplx_t omega2 = omega*omega;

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
        MODEL1D_LAYER_STATE *lay = &mstat->layers[i];
        cplx_t va2 = GRT_SQUARE(mod1d->Va[i]*atna);
        cplx_t vb2 = GRT_SQUARE(mod1d->Vb[i]*atnb);
        lay->atna = atna;
        lay->atnb = atnb;
        lay->mu = vb2*mod1d->Rho[i];
        lay->lambda = va2*mod1d->Rho[i] - 2.0*lay->mu;
        lay->delta = (lay->lambda + lay->mu)/(lay->lambda + 3.0*lay->mu);
        lay->sa2 = 1.0/va2;
        lay->sb2 = mod1d->isLiquid[i] ? 0.0 : 1.0/vb2;
        lay->xi2 = vb2/va2;
        lay->ka2 = omega2*lay->sa2;
        lay->kb2 = omega2*lay->sb2;
        lay->pressure = mod1d->isLiquid[i] ? -mod1d->Rho[i]*omega2 : 0.0;
    }
}


/** 固体 P-SV 单向阻抗，近重根时避免直接计算 a-b 和 k^2-a*b */
static void update_solid_impedance(MODEL1D_LAYER_STATE *lay, cplx_t k)
{
    cplx_t a = lay->a;
    cplx_t b = lay->b;
    cplx_t xi2 = lay->xi2;

    // (k^2-a*b)(a+b) = kb2*(a+xi2*b)，同速且共同临界时取 chi=0 的极限
    lay->chi = (xi2 == 1.0) ? 0.0 : (1.0-xi2)/(a+b);
    lay->d = lay->kb2*lay->chi;

    /*
     * (a+b)*chi = 1-xi2,    d = a-b = kb2*chi
     * G = (k^2-a*b)/kb2 = xi2 + a*chi = 1 - b*chi
     * H = 2*G-1 = (2*xi2-1) + 2*a*chi = 1 - 2*b*chi = xi2 + d*chi
     *
     * H 的三种修正项共用 chi，按 min(2*|a|, 2*|b|, |d|) 选择等价式
     *
     *   典型情形           最小项      G               H
     *   P 临界附近         2*|a|       xi2 + a*chi     (2*xi2-1) + 2*a*chi
     *   S 临界附近         2*|b|       1 - b*chi       1 - 2*b*chi
     *   近重根 a ~ b       |d|         xi2 + a*chi     xi2 + d*chi
     *
     * P 临界附近若 lambda = 0，G = 1/2 + a*chi，先求 G 再算 2*G-1 可能丢失一阶项 2*a*chi
     * S 临界时 b = 0，直接得到 G = H = 1，避免 xi2 + a*chi 的舍入误差使 zc 偏离 mu*k
     * 大慢度下 a ~ b ~ k，直接求 a-b 和 k^2-a*b 均易相消，故用 d = kb2*chi 和 G = xi2 + a*chi
     */
    real_t abs2a = 2.0*cabs(a);
    real_t abs2b = 2.0*cabs(b);
    real_t absd  = cabs(lay->d);
    if(abs2b < abs2a && abs2b <= absd){
        lay->G = 1.0 - b*lay->chi;
        lay->H = 1.0 - 2.0*b*lay->chi;
    } else {
        lay->G = xi2 + a*lay->chi;
        lay->H = (abs2a <= absd) ? (2.0*xi2 - 1.0) + 2.0*a*lay->chi : xi2 + lay->d*lay->chi;
    }

    cplx_t m = lay->mu/lay->G;
    lay->za = m*a;
    lay->zb = m*b;
    lay->zc = m*k*lay->H;
}


void grt_update_mod1d_state_k(MODEL1D_STATE *mstat, cplx_t k, GRT_WAVE_TYPE waves)
{
    const MODEL1D *mod1d = mstat->mod1d;
    cplx_t omega = mstat->omega;
    if(omega == 0.0){
        GRTRaiseError("Computing horizontal slowness requires a nonzero angular frequency.");
    }
    mstat->k = k;
    mstat->c_phase = (k == 0.0) ? 0.0 : omega/k;
    mstat->p = k/omega;
    mstat->p2 = mstat->p*mstat->p;

    for(size_t i = 0; i < mod1d->n; ++i){
        MODEL1D_LAYER_STATE *lay = &mstat->layers[i];
        if(mod1d->srcrcv_isInserted && (i == mod1d->isrc || i == mod1d->ircv)){
            *lay = mstat->layers[i-1];
            continue;
        }

        // 复频率下按 omega 与垂向慢度的乘积选根，确保传播因子不增长
        if(mod1d->isLiquid[i]){
            lay->etb = mstat->p;
        } else {
            lay->etb = select_vertical_root(omega, sqrt(mstat->p2 - lay->sb2));
            lay->b = omega*lay->etb;
        }
        if(waves == GRT_WAVE_SH){
            continue;
        }
        lay->eta = select_vertical_root(omega, sqrt(mstat->p2 - lay->sa2));
        lay->a = omega*lay->eta;
        if(!mod1d->isLiquid[i]){
            update_solid_impedance(lay, k);
        }
    }
}


void grt_free_mod1d_state(MODEL1D_STATE *mstat)
{
    GRT_SAFE_FREE_PTR(mstat->layers);
    GRT_SAFE_FREE_PTR(mstat);
}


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
