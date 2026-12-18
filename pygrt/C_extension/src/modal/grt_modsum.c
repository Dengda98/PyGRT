/**
 * @file   grt_modsum.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-08
 * 
 *     根据计算的相速度频散(本征值)，使用模态叠加（modal summation）计算面波格林函数
 * 
 */

#include "grt.h"

// 一些变量的非零默认值
#define GRT_GREENFN_N_UPSAMPLE    1
#define GRT_MODSUM_F_TAPER_HIGH 0.05  ///< 高频端窗宽占频带宽度的默认比例
#define GRT_GREENFN_G_EX       true
#define GRT_GREENFN_G_VF       true
#define GRT_GREENFN_G_HF       true
#define GRT_GREENFN_G_DC       true

/** 该子模块的参数控制结构体 */
typedef struct {
    /* 输入频散文件 */
    struct {
        bool active;
        char *s_filepath;
    } C;
    /* 阶数范围 */
    struct {
        bool active;
        size_t *modes;
        size_t nmode;
    } N;
    /** 计算频带及两端的半余弦窗 */
    struct {
        bool active;
        real_t freq1;       ///< 频带下限，Hz
        real_t freq2;       ///< 频带上限，Hz
        real_t taper_low;   ///< 低频端窗宽占频带宽度的比例
        real_t taper_high;  ///< 高频端窗宽占频带宽度的比例
    } F;
    /* 输入震源和台站深度，计算面波格林函数 */
    struct {
        bool active;
        bool s_active;
        bool r_active;
        size_t ndepsrc;
        real_t *depsrcs;
        size_t ndeprcv;
        real_t *deprcvs;
        real_t depsrc;
        real_t deprcv;
        char *s_depsrc;
        char *s_deprcv;
    } D;
    /* 面波格林函数输出路径 */
    struct {
        bool active;
        char *s_output_dir;
    } O;
    /** 时间延迟 */
    struct {
        bool active;
        real_t delayT0;
        real_t delayV0;
        bool refFirstP;  ///< 是否参考初至P
    } E;
    /* 震中距数组 */
    struct {
        bool active;
        char *s_raw;
        char **s_rs;
        real_t *rs;
        size_t nr;
    } R;
    /** 多线程 */
    struct {
        bool active;
        int nthreads; ///< 线程数
    } P;
    /** 输出哪些震源的格林函数 */
    struct {
        bool active;
        bool doEX;
        bool doVF;
        bool doHF;
        bool doDC;
    } G;
    /** 是否计算空间导数 */
    struct {
        bool active;
    } e;
    /* 升采样倍数 */
    struct {
        bool active;
        int upsample_n;
    } W;

} GRT_MODULE_CTRL;


/** 释放结构体的内存 */
static void free_Ctrl(GRT_MODULE_CTRL *Ctrl){
    // C
    GRT_SAFE_FREE_PTR(Ctrl->C.s_filepath);
    // N
    GRT_SAFE_FREE_PTR(Ctrl->N.modes);

    // D
    GRT_SAFE_FREE_PTR(Ctrl->D.depsrcs);
    GRT_SAFE_FREE_PTR(Ctrl->D.deprcvs);
    GRT_SAFE_FREE_PTR(Ctrl->D.s_depsrc);
    GRT_SAFE_FREE_PTR(Ctrl->D.s_deprcv);
    // O
    GRT_SAFE_FREE_PTR(Ctrl->O.s_output_dir);
    // R
    GRT_SAFE_FREE_PTR_ARRAY(Ctrl->R.s_rs, Ctrl->R.nr);
    GRT_SAFE_FREE_PTR(Ctrl->R.s_raw);
    GRT_SAFE_FREE_PTR(Ctrl->R.rs);

    GRT_SAFE_FREE_PTR(Ctrl);
}

/** 打印使用说明 */
static void print_help(){
printf("\n"
"[grt modsum] %s\n\n", GRT_VERSION);printf(
"    Compute the surface-wave Green's Functions using the Modal Summation.\n"
"\n"
"    Read the model and boundaries from the eigenv phase-velocity file.\n"
"\n"
"    Use equidistant frequency points in eigenv, for example -F0/<fmax>/<df>.\n"
"\n\n"
"Usage:\n"
"---------------------------------------------------------------------\n"
"    grt modsum -C<path> (-D<depsrc>/<deprcv> | -Ds<source> -Dr<receiver>) -O<outdir> \n"
"         -R<r1>,<r2>[,...]|<r1>/<r2>/<dr>|<file> [-F[<f1>/<f2>][+l<low>][+h<high>]]\n"
"         [-N[<n1>][/<n2>][/<dn>]] [-E[p]<t0>[/<v0>]] [-Ge|v|h|s]\n"
"         [-P<nthreads>] [-W<fac>] [-e] [-h]\n"
"\n\n"
"Options:\n"
"----------------------------------------------------------------\n"
"    -C<path>    Input dispersion result file from module `eigenv` \n"
"                (.nc format)\n"
"\n"
"    -D<depsrc>/<deprcv>\n"
"                 <depsrc>: source depth (km).\n"
"                 <deprcv>: receiver depth (km).\n"
"                 Mutually exclusive with -Ds/-Dr.\n"
"\n"
"    -Ds<source>  Source depth list (km), same syntax as -R.\n"
"                 Must be paired with -Dr.\n"
"\n"
"    -Dr<receiver>\n"
"                 Receiver depth list (km), same syntax as -Ds.\n"
"                 Must be paired with -Ds.\n"
"\n"
"    -O<outdir>   Directory path for saving output.\n"
"                 The model stored in the nc file is written \n"
"                 into <outdir> using the stored model name.\n"
"\n"
"    -R<r1>,<r2>[,...]|<r1>/<r2>/<dr>|<file>\n"
"                 Multiple epicentral distances (km), support three ways:\n"
"                 + <r1>,<r2>[,...]: separated by comma.\n"
"                 + <r1>/<r2>/<dr>:  equal distance <dr> within [r1,r2].\n"
"                 + <file>: each line contains a distance value.\n"
"                   Values must be strictly ascending.\n"
"\n"
"    -F[<f1>/<f2>][+l<low>][+h<high>]\n"
"                 Select the frequency range in Hz (default: all).\n"
"                 <f1>: lower frequency, -1 selects zero.\n"
"                 <f2>: upper frequency, -1 selects Nyquist.\n"
"                 Modal summation uses positive frequencies only.\n"
"                 Zero-phase half-cosine tapers as fractions of the band width:\n"
"                 +l<low>:  low-frequency end (default: 0).\n"
"                 +h<high>: high-frequency end (default: %.2f).\n", GRT_MODSUM_F_TAPER_HIGH); printf(
"                 Each fraction must be in [0, 1]. Use +h0 to disable the default taper.\n"
"\n"
"    -N[<n1>][/<n2>][/<dn>]\n"
"                Select the order range from the input file, \n"
"                0 means fundamental mode.\n"
"                <n1>: start order\n"
"                <n2>: end order\n"
"                <dn>: order interval\n"
"                + If -N is not given, equal to -N0.\n"
"                + If set an empty -N, means all orders will be considered.\n"
"                + If set -N<n1>/<n2>, means set min/max range.\n"
"\n"
"    -E[p]<t0>[/<v0>]\n"
"                 Introduce the time shift in results. The times series \n"
"                 starts at the travel time = <t0> + dist/<v0>, where dist is the\n"
"                 straight-line distance between source and \n"
"                 receiver.\n"
"                 <t0>: reference offset (s), default t0=0.0\n"); printf(
"                 <v0>: reference velocity (km/s), \n"
"                       default 0.0 not use. \n"
"                 -Ep<t0>: \n"
"                       the delay (the begining time) will be <t0> + first P, \n"
"                       e.g., -Ep-10.\n"
"                 If -E is not used, then the first time sample will be the origin time.\n"
"\n"
"    -Ge|v|h|s\n"
"                 Designed to choose which kind of source's Green's \n"
"                 functions will be computed, default is all (-Gevhs). \n"
"                 <e>: Explosion (EX)\n"
"                 <v>: Vertical Force (VF)\n"
"                 <h>: Horizontal Force (HF)\n"
"                 <s>: Shear (DC)\n"
"\n"
"    -P<n>        Number of threads. Default use all cores.\n"
"\n"
"    -W<fac>      upsampling factor (integer)\n"
"                 i.e.  nt <-- nt * <fac>\n"
"                       dt <-- dt / <fac>\n"
"\n"
"    -e           Compute the spatial derivatives, ui_z and ui_r,\n"
"                 of displacement u. In filenames, prefix \"r\" means \n"
"                 ui_r and \"z\" means ui_z. The units of derivatives\n"
"                 for different sources are: \n"
"                 + Explosion:     1e-25 /(dyne·cm)\n"
"                 + Single Force:  1e-20 /(dyne)\n"
"                 + Shear:         1e-25 /(dyne·cm)\n"
"\n"
"    -h           Display this help message.\n"
"\n\n"
"Examples:\n"
"----------------------------------------------------------------\n"
"    grt modsum -Cphase_R.nc -D2/0 -R5/100/5 -OGRN_NM -W5 -e\n"
"\n\n\n"
);
}


/** 从命令行中读取选项，处理后记录到全局变量中 */
static void getopt_from_command(GRT_MODULE_CTRL *Ctrl, int argc, char **argv){
    // 先为个别参数设置非0初始值
    Ctrl->W.upsample_n = GRT_GREENFN_N_UPSAMPLE;
    Ctrl->F.freq1 = -1.0;
    Ctrl->F.freq2 = -1.0;
    Ctrl->F.taper_high = GRT_MODSUM_F_TAPER_HIGH;

    Ctrl->G.doEX = GRT_GREENFN_G_EX;
    Ctrl->G.doVF = GRT_GREENFN_G_VF;
    Ctrl->G.doHF = GRT_GREENFN_G_HF;
    Ctrl->G.doDC = GRT_GREENFN_G_DC;

    int opt;
    while ((opt = getopt(argc, argv, ":C:N::F:D:O:E:R:G:W:P:eh" )) != -1) {
        switch (opt) {
            // 频散文件
            case 'C':
                Ctrl->C.active = true;
                Ctrl->C.s_filepath = strdup(optarg);
                break;

            // 阶数范围 -N[n1][/n2][/dn]
            case 'N':
                Ctrl->N.active = true;
                // 没有参数，直接跳过
                if(optarg==NULL)  break;
                {
                    ssize_t a1, a2, dif;
                    a1 = a2 = 0;
                    dif = 1;
                    int nscan = sscanf(optarg, "%zd/%zd/%zd", &a1, &a2, &dif);
                    if( !(nscan == 1 || nscan == 2 || nscan == 3)){
                        GRTBadOptionError(N, "");
                    }
                    if(nscan == 1 && a1 < 0){
                        GRTBadOptionError(N, "Can't set a single negative value.");
                    }
                    if(nscan == 1){
                        a2 = a1;
                        dif = 1;
                    }
                    else if(nscan >=2){
                        if(dif <= 0){
                            GRTBadOptionError(N, "Can't set negative dn(%zd).", dif);
                        }
                        if(a1 < 0 || a2 < 0){
                            GRTBadOptionError(N, "Can't set nonpositive n1(%zd), n2(%zd).", a1, a2);
                        }
                        if(a1 > a2){
                            GRTBadOptionError(N, "n1(%zd) > n2(%zd).", a1, a2);
                        }
                    }
                    Ctrl->N.nmode = (a2 - a1) / dif + 1;
                    Ctrl->N.modes = GRT_SAFE_CALLOC(Ctrl->N.nmode, sizeof(size_t));
                    for(size_t i=0; i < Ctrl->N.nmode; ++i){
                        Ctrl->N.modes[i] = a1 + dif*i;
                    }
                }
                break;

            // 计算频带及两端的半余弦窗 -F[<f1>/<f2>][+l<low>][+h<high>]
            case 'F':
                Ctrl->F.active = true;
                {
                    const char *p = optarg;
                    int nread;
                    if(*p != '+'){
                        if(sscanf(p, "%lf/%lf%n", &Ctrl->F.freq1, &Ctrl->F.freq2, &nread) != 2){
                            GRTBadOptionError(F, "Expected f1/f2.");
                        }
                        p += nread;
                    }

                    // 可只设置窗宽，保留默认的全频带
                    while(*p){
                        char side;
                        real_t ratio;
                        if(sscanf(p, "+%c%lf%n", &side, &ratio, &nread) != 2 || (side != 'l' && side != 'h')){
                            GRTBadOptionError(F, "Expected +l<low> or +h<high>.");
                        }
                        if(!(ratio >= 0.0 && ratio <= 1.0)){
                            GRTBadOptionError(F, "Taper ratio +%c must be in [0, 1].", side);
                        }
                        if(side == 'l'){
                            Ctrl->F.taper_low = ratio;
                        } else {
                            Ctrl->F.taper_high = ratio;
                        }
                        p += nread;
                    }
                }
                break;

            // 输入震源和台站深度、震中距和保存目录，计算面波格林函数
            // 震源和场点深度， -Ddepsrc/deprcv
            case 'D':
                if(optarg[0] == 's'){
                    Ctrl->D.s_active = true;
                    Ctrl->D.depsrcs = grt_parse_real_array(optarg + 1, &Ctrl->D.ndepsrc, NULL, 's');
                } else if(optarg[0] == 'r'){
                    Ctrl->D.r_active = true;
                    Ctrl->D.deprcvs = grt_parse_real_array(optarg + 1, &Ctrl->D.ndeprcv, NULL, 'r');
                } else {
                    Ctrl->D.active = true;
                    real_t depsrc, deprcv;
                    if(2 != sscanf(optarg, "%lf/%lf", &depsrc, &deprcv)){
                        GRTBadOptionError(D, "");
                    }
                    if(depsrc < 0.0 || deprcv < 0.0){
                        GRTBadOptionError(D, "Negative value in -D is not supported.");
                    }
                    Ctrl->D.ndepsrc = 1;
                    Ctrl->D.ndeprcv = 1;
                    Ctrl->D.depsrcs = GRT_SAFE_CALLOC(1, sizeof(real_t));
                    Ctrl->D.deprcvs = GRT_SAFE_CALLOC(1, sizeof(real_t));
                    Ctrl->D.depsrcs[0] = depsrc;
                    Ctrl->D.deprcvs[0] = deprcv;
                }
                break;
            
            // 输出路径 -Ooutput_dir
            case 'O':
                Ctrl->O.active = true;
                Ctrl->O.s_output_dir = strdup(optarg);
                break;

            // 时间延迟 -E[p]<t0>[/<v0>]
            case 'E':
                Ctrl->E.active = true;
                if(optarg[0] == 'p'){
                    Ctrl->E.refFirstP = true;
                    if(1 != sscanf(optarg+1, "%lf", &Ctrl->E.delayT0)){
                        GRTBadOptionError(E, "");
                    };
                    if(Ctrl->E.delayT0 >= 0.0){
                        GRTBadOptionError(E, "Can't set positive t0(%f) in -Ep.", Ctrl->E.delayT0);
                    }
                } else {
                    if(0 == sscanf(optarg, "%lf/%lf", &Ctrl->E.delayT0, &Ctrl->E.delayV0)){
                        GRTBadOptionError(E, "");
                    };
                    if(Ctrl->E.delayV0 < 0.0){
                        GRTBadOptionError(E, "Can't set negative v0(%f) in -E.", Ctrl->E.delayV0);
                    }
                }
                break;

            // 震中距数组，-R<r1>,<r2>[,...]|<r1>/<r2>/<dr>|<file>
            case 'R':
                Ctrl->R.active = true;
                Ctrl->R.s_raw = strdup(optarg);
                Ctrl->R.rs = grt_parse_real_array(optarg, &Ctrl->R.nr, &Ctrl->R.s_rs, 'R');
                break;

            // 选择要计算的格林函数 -Ge|v|h|s
            case 'G': 
                Ctrl->G.active = true;
                // 先全部置否
                Ctrl->G.doEX = Ctrl->G.doVF = Ctrl->G.doHF = Ctrl->G.doDC = false;
                for(size_t i=0; i < strlen(optarg); ++i){
                    switch (optarg[i]) {
                        case 'e':
                            Ctrl->G.doEX = true;
                            break;
                        case 'v':
                            Ctrl->G.doVF = true;
                            break;
                        case 'h':
                            Ctrl->G.doHF = true;
                            break;
                        case 's':
                            Ctrl->G.doDC = true;
                            break;
                        default:
                            GRTBadOptionError(G, "unknown type %c.", optarg[i]);
                            break;
                    }
                }
                // 至少要有一个真
                if(!(Ctrl->G.doEX || Ctrl->G.doVF || Ctrl->G.doHF || Ctrl->G.doDC)){
                    GRTBadOptionError(G, "At least set one true value.");
                }
                break;

            // 升采样倍数
            case 'W':
                Ctrl->W.active = true;
                if(1 != sscanf(optarg, "%d", &Ctrl->W.upsample_n)){
                    GRTBadOptionError(W, "");
                };
                if(Ctrl->W.upsample_n <= 0){
                    GRTBadOptionError(W, "need positive integer, but get (%d).", Ctrl->W.upsample_n);
                }
                break;
            
            // 多线程数 -Pnthreads
            case 'P':
                Ctrl->P.active = true;
                if(1 != sscanf(optarg, "%d", &Ctrl->P.nthreads)){
                    GRTBadOptionError(P, "");
                };
                if(Ctrl->P.nthreads <= 0){
                    GRTBadOptionError(P, "Nonpositive value is not supported.");
                }
                grt_set_num_threads(Ctrl->P.nthreads);
                break;

            // 是否计算位移空间导数
            case 'e':
                Ctrl->e.active = true;
                break;

            GRT_Common_Options_in_Switch((char)(optopt));

        }
    }


    // 检查必须设置的参数是否有设置
    GRTCheckOptionSet(argc > 1);
    GRTCheckOptionActive(Ctrl, C);
    GRTCheckOptionActive(Ctrl, O);
    GRTCheckOptionActive(Ctrl, R);

    if(Ctrl->D.active && (Ctrl->D.s_active || Ctrl->D.r_active)){
        GRTRaiseError("Options -D and -Ds/-Dr are mutually exclusive.");
    }
    if(Ctrl->D.s_active != Ctrl->D.r_active){
        GRTRaiseError("Options -Ds and -Dr must be set together.");
    }
    if(!Ctrl->D.active && !Ctrl->D.s_active && !Ctrl->D.r_active){
        GRTRaiseError("Depth option required: -D<depsrc>/<deprcv> or -Ds... -Dr...");
    }
    Ctrl->D.active = true;

    // -N 的默认项，仅处理基阶
    if( ! Ctrl->N.active ){
        Ctrl->N.nmode = 1;
        Ctrl->N.modes = GRT_SAFE_CALLOC(Ctrl->N.nmode, sizeof(size_t));
        Ctrl->N.modes[0] = 0;
    }
    
}


/** 仅在走时计算中插入源台虚拟界面，保留本征函数使用的物理层号和界面归属 */
static void compute_modsum_travt(const MODEL1D *mod1d, size_t nr, const real_t *rs, real_t (*travtPS)[2])
{
    // 有限底界面的末行仅为占位，不参与折射波走时计算
    size_t nmaterial = mod1d->botbound == GRT_BOUND_HALFSPACE ? mod1d->n : mod1d->n - 1;
    size_t n = nmaterial + 2;
    real_t *thk = GRT_SAFE_MALLOC(n * sizeof(real_t));
    real_t *va = GRT_SAFE_MALLOC(n * sizeof(real_t));
    real_t *vb = GRT_SAFE_MALLOC(n * sizeof(real_t));

    // 从浅到深逐次分层，同深时也保留两个虚拟界面之间的零厚度层
    size_t imin = GRT_MIN(mod1d->isrc, mod1d->ircv) + 1;
    size_t imax = GRT_MAX(mod1d->isrc, mod1d->ircv) + 2;
    real_t depmin = fmin(mod1d->depsrc, mod1d->deprcv);
    real_t depmax = fmax(mod1d->depsrc, mod1d->deprcv);
    size_t i = 0;
    real_t top = 0.0;
    for(size_t j = 0; j < n; ++j){
        va[j] = mod1d->Va[i];
        vb[j] = mod1d->Vb[i];
        real_t bottom;
        if(j + 1 == imin)      bottom = depmin;
        else if(j + 1 == imax) bottom = depmax;
        else {
            bottom = mod1d->Dep[i] + mod1d->Thk[i];
            ++i;
        }
        thk[j] = bottom - top;
        top = bottom;
    }

    for(size_t ir = 0; ir < nr; ++ir){
        travtPS[ir][0] = grt_compute_travt1d(thk, va, n, imin, imax, rs[ir]);
        travtPS[ir][1] = grt_compute_travt1d(thk, vb, n, imin, imax, rs[ir]);
    }
    GRT_SAFE_FREE_PTR(thk);
    GRT_SAFE_FREE_PTR(va);
    GRT_SAFE_FREE_PTR(vb);
}


/** 计算一个震源深度和台站深度组合的面波格林函数 */
static void compute_modsum_one(
    GRT_MODULE_CTRL *Ctrl, MODEL1D *mod1d, EIGENFN_INFO *eigfnmet, GRNSPEC *grn)
{
    // 不再插入虚拟层，直接记录震源和台站所在的真实层位
    bool bottom_halfspace = mod1d->botbound == GRT_BOUND_HALFSPACE;
    bool source_below_bottom = Ctrl->D.depsrc > mod1d->Dep[mod1d->n - 1];
    bool receiver_below_bottom = Ctrl->D.deprcv > mod1d->Dep[mod1d->n - 1];
    if(!bottom_halfspace && (source_below_bottom || receiver_below_bottom)){
        GRTRaiseError("Source or receiver depth exceeds the finite bottom.");
    }
    grt_set_mod1d_depths(mod1d, Ctrl->D.depsrc, Ctrl->D.deprcv);
    for(mod1d->isrc=0; mod1d->isrc < mod1d->n-1; ++mod1d->isrc){
        if(mod1d->Dep[mod1d->isrc+1] >= Ctrl->D.depsrc)  break; 
    }
    for(mod1d->ircv=0; mod1d->ircv < mod1d->n-1; ++mod1d->ircv){
        if(mod1d->Dep[mod1d->ircv+1] >= Ctrl->D.deprcv)  break; 
    }

    // 当震源位于液体层中时，仅允许计算爆炸源对应的格林函数
    if(mod1d->isLiquid[mod1d->isrc]){
        Ctrl->G.doHF = Ctrl->G.doVF = Ctrl->G.doDC = false;
    }

    grt_grnspec_allocate_u(grn);
    grt_modsum_grn_spec(mod1d, eigfnmet->wtype, eigfnmet, grn);
    grt_grnspec_taper(grn, Ctrl->F.freq1, Ctrl->F.freq2, Ctrl->F.taper_low, Ctrl->F.taper_high);

    // 升采样仅在反变换时补零
    size_t nt = 2 * (grn->nf - 1) * Ctrl->W.upsample_n;
    real_t df = grn->freqs[1];
    real_t dt = 1.0 / (nt * df);
    FFTW_HOLDER *fh = grt_create_fftw_holder_C2R_1D(nt, dt, grn->nf, df);

    // 建立SAC头文件，包含必要的头变量
    SACHEAD refhead = new_sac_head(fh->dt, fh->nt, 0);
    // 发震时刻作为参考时刻
    refhead.o = 0.0;
    refhead.iztype = IO;
    // 记录震源和台站深度
    refhead.evdp = Ctrl->D.depsrc; // km
    refhead.stel = (-1.0)*Ctrl->D.deprcv*1e3; // m
    // 写入虚频率
    GRT_SACHEAD_SET_IMAG_FREQ(&refhead, 0.0);
    // 写入接受点的Vp,Vs,rho
    GRT_SACHEAD_SET_RCV_VP(&refhead,     mod1d->Va[mod1d->ircv]);
    GRT_SACHEAD_SET_RCV_VS(&refhead,     mod1d->Vb[mod1d->ircv]);
    GRT_SACHEAD_SET_RCV_RHO(&refhead,    mod1d->Rho[mod1d->ircv]);
    GRT_SACHEAD_SET_RCV_QP_INV(&refhead, mod1d->Qainv[mod1d->ircv]);
    GRT_SACHEAD_SET_RCV_QS_INV(&refhead, mod1d->Qbinv[mod1d->ircv]);
    // 写入震源点的Vp,Vs,rho
    GRT_SACHEAD_SET_SRC_VP(&refhead,  mod1d->Va[mod1d->isrc]);
    GRT_SACHEAD_SET_SRC_VS(&refhead,  mod1d->Vb[mod1d->isrc]);
    GRT_SACHEAD_SET_SRC_RHO(&refhead, mod1d->Rho[mod1d->isrc]);
    
    // 为每个震中距设置对应的变量
    real_t (*travtPS)[2] = GRT_SAFE_CALLOC(grn->nr, sizeof(real_t)*2);
    compute_modsum_travt(mod1d, grn->nr, Ctrl->R.rs, travtPS);
    real_t *begintimes = GRT_SAFE_CALLOC(grn->nr, sizeof(real_t));
    char **outputdirs = GRT_SAFE_CALLOC(grn->nr, sizeof(char *));
    for(size_t ir = 0; ir < Ctrl->R.nr; ++ir){
        real_t dist = Ctrl->R.rs[ir];

        outputdirs[ir] = NULL;
        GRT_SAFE_ASPRINTF(&outputdirs[ir], "%s/%s_%s_%s_%s", 
            Ctrl->O.s_output_dir, mod1d->modelname,
            Ctrl->D.s_depsrc, Ctrl->D.s_deprcv, Ctrl->R.s_rs[ir]);

        // 时间延迟
        {
            real_t delayT = 0.0;
            if (! Ctrl->E.refFirstP){
                delayT = Ctrl->E.delayT0;
                if(Ctrl->E.delayV0 > 0.0)   delayT += hypot( dist, Ctrl->D.deprcv - Ctrl->D.depsrc ) / Ctrl->E.delayV0;
            } else {
                delayT = Ctrl->E.delayT0 + travtPS[ir][0];
            }
            begintimes[ir] = delayT;
        }
    }

    const char *validChnls = (eigfnmet->wtype == GRT_DISPERSION_RAYL)? "ZR" : "T";

    // 反傅里叶变换后保存到SAC文件
    grt_grnspec_save_waveforms(
        &refhead, grn, travtPS, begintimes, outputdirs, fh,
        validChnls, true, Ctrl->G.doEX, Ctrl->G.doVF, Ctrl->G.doHF, Ctrl->G.doDC);

    // 释放内存
    for(size_t ir = 0; ir < Ctrl->R.nr; ++ir){
        GRT_SAFE_FREE_PTR(outputdirs[ir]);
    }
    GRT_SAFE_FREE_PTR(outputdirs);
    GRT_SAFE_FREE_PTR(travtPS);
    GRT_SAFE_FREE_PTR(begintimes);
    grt_grnspec_free_u(grn);
    grt_destroy_fftw_holder(fh);
}


/* 子模块主函数 */
int modsum_main(int argc, char **argv){
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));

    // 传入参数
    getopt_from_command(Ctrl, argc, argv);

    // 读取频散及其中保存的模型
    MODEL1D *mod1d = NULL;
    EIGENV_INFO *eigmet = GRT_SAFE_CALLOC(1, sizeof(EIGENV_INFO));
    grt_read_dispersion(Ctrl->C.s_filepath, eigmet, &mod1d);

    // 频散文件的正频率点必须依次对应 FFT 网格上的 df, 2*df, ...
    if(eigmet->nf < 2){
        GRTRaiseError("Generate the input dispersion with equidistant frequency points using eigenv -F0/<fmax>/<df>.");
    }
    real_t df = eigmet->freqs[0];
    for(size_t iw = 0; iw < eigmet->nf; ++iw){
        real_t expected = (iw + 1)*df;
        real_t tolerance = 1e-8*df;
        if(!(df > 0.0 && fabs(eigmet->freqs[iw] - expected) <= tolerance)){
            GRTRaiseError("Input frequencies must be evenly spaced starting at df. Use eigenv -F0/<fmax>/<df>.");
        }
    }

    // 与全波解一致，先在完整 FFT 网格上确定频带和加窗范围
    real_t nyquist = eigmet->nf * df;
    Ctrl->F.freq1 = GRT_MAX(0.0, Ctrl->F.freq1);
    if(Ctrl->F.freq2 < 0.0 || Ctrl->F.freq2 > nyquist){
        Ctrl->F.freq2 = nyquist;
    }
    if(!(Ctrl->F.freq1 <= Ctrl->F.freq2)){
        GRTBadOptionError(F, "The lower frequency exceeds the available upper frequency.");
    }

    GRNSPEC grn = {0};
    grn.nf = eigmet->nf + 1;
    grn.nf1 = ceil(Ctrl->F.freq1 / df - 1e-8);
    grn.nf2 = floor(Ctrl->F.freq2 / df + 1e-8);
    if(grn.nf1 > grn.nf2){
        GRTBadOptionError(F, "No frequency samples lie in the requested range.");
    }
    grn.freqs = GRT_SAFE_MALLOC(grn.nf * sizeof(real_t));
    for(size_t iw = 0; iw < grn.nf; ++iw){
        grn.freqs[iw] = iw * df;
    }
    grn.nr = Ctrl->R.nr;
    grn.rs = Ctrl->R.rs;
    grn.calc_upar = Ctrl->e.active;

    // 仅筛选一次，多个深度组合复用同一份频散和按需建立的 GRT 参考层
    real_t freqs[2] = {grn.freqs[grn.nf1], grn.freqs[grn.nf2]};
    EIGENFN_INFO *eigfnmet = GRT_SAFE_CALLOC(1, sizeof(EIGENFN_INFO));
    grt_filter_eigenfn_info(
        2, freqs, true,
        Ctrl->N.nmode, Ctrl->N.modes, eigmet, eigfnmet);
    eigfnmet->cpar_nz = mod1d->n;

    eigfnmet->eigfn = GRT_SAFE_CALLOC(eigfnmet->nf, sizeof(EIGENFN *));
    for(size_t iw = 0; iw < eigfnmet->nf; ++iw){
        eigfnmet->eigfn[iw] = GRT_SAFE_CALLOC(eigfnmet->eigv[iw].n, sizeof(EIGENFN));
    }

    // 建立保存目录并检查已有内容
    GRTCheckMakeDir(Ctrl->O.s_output_dir);
    grt_check_greenfn_output_dir(Ctrl->O.s_output_dir, mod1d->modelname);

    // 将模型数组导出到输出根目录，便于后续流程取用
    {
        char *model_copy = NULL;
        GRT_SAFE_ASPRINTF(&model_copy, "%s/%s", Ctrl->O.s_output_dir, mod1d->modelname);
        grt_write_modarr_to_file(model_copy, mod1d->nmodarr, mod1d->modarr);
        GRT_SAFE_FREE_PTR(model_copy);
    }

    // 在目录中保留命令
    char *dummy = NULL;
    GRT_SAFE_ASPRINTF(&dummy, "%s/command", Ctrl->O.s_output_dir);
    FILE *fp = GRTCheckOpenFile(dummy, "a");
    fprintf(fp, GRT_MAIN_COMMAND " ");  // 主程序名
    for(int i=0; i<argc; ++i){
        fprintf(fp, "%s ", argv[i]);
    }
    fprintf(fp, "\n");
    fclose(fp);
    GRT_SAFE_FREE_PTR(dummy);

    bool doEX = Ctrl->G.doEX;
    bool doVF = Ctrl->G.doVF;
    bool doHF = Ctrl->G.doHF;
    bool doDC = Ctrl->G.doDC;

    for(size_t is = 0; is < Ctrl->D.ndepsrc; ++is){
        for(size_t irc = 0; irc < Ctrl->D.ndeprcv; ++irc){
            Ctrl->D.depsrc = Ctrl->D.depsrcs[is];
            Ctrl->D.deprcv = Ctrl->D.deprcvs[irc];
            Ctrl->G.doEX = doEX;
            Ctrl->G.doVF = doVF;
            Ctrl->G.doHF = doHF;
            Ctrl->G.doDC = doDC;
            GRT_SAFE_FREE_PTR(Ctrl->D.s_depsrc);
            GRT_SAFE_FREE_PTR(Ctrl->D.s_deprcv);
            GRT_SAFE_ASPRINTF(&Ctrl->D.s_depsrc, "%.17g", Ctrl->D.depsrc);
            GRT_SAFE_ASPRINTF(&Ctrl->D.s_deprcv, "%.17g", Ctrl->D.deprcv);
            compute_modsum_one(Ctrl, mod1d, eigfnmet, &grn);
        }
    }

    GRT_SAFE_FREE_PTR(grn.freqs);
    grt_free_eigenfn_info(eigfnmet);
    grt_free_mod1d(mod1d);
    grt_free_eigenv_info(eigmet);
    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}
