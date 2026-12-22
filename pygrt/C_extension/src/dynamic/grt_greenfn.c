/**
 * @file   grt_greenfn.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2024-11-28
 *
 *    计算不同震源的层状介质全波解
 *
 */

#include "grt.h"

// 一些变量的非零默认值
#define GRT_GREENFN_N_ZETA        0.8   ///< 虚频率系数
#define GRT_GREENFN_N_UPSAMPLE    1     ///< 升采样倍数
#define GRT_GREENFN_H_FREQ1      -1.0   ///< 使用零频作为频带下限
#define GRT_GREENFN_H_FREQ2      -1.0   ///< 使用 Nyquist 频率作为频带上限
#define GRT_GREENFN_H_TAPER_HIGH 0.05   ///< 高频端窗宽占频带宽度的比例
#define GRT_GREENFN_A_TOL        1e-3   ///< 自适应波数采样容差
#define GRT_GREENFN_K_VMIN        0.1   ///< 参考速度下限，km/s
#define GRT_GREENFN_K_K0         50.0   ///< 零频积分上限系数
#define GRT_GREENFN_K_AMPK       2.0    ///< 频率项放大系数
#define GRT_GREENFN_G_EX       true     ///< 输出爆炸源
#define GRT_GREENFN_G_VF       true     ///< 输出垂直单力源
#define GRT_GREENFN_G_HF       true     ///< 输出水平单力源
#define GRT_GREENFN_G_DC       true     ///< 输出双力偶源

/** 该子模块的参数控制结构体 */
typedef struct {
    /** 输入模型 */
    struct {
        bool active;
        char *s_modelpath;          ///< 模型路径
    } M;
    /** 震源和接收器深度 */
    struct {
        bool active;
        bool s_active;              ///< 是否指定 -Ds
        bool r_active;              ///< 是否指定 -Dr
        size_t ndepsrc;             ///< 震源深度个数
        real_t *depsrcs;            ///< 震源深度数组
        size_t ndeprcv;             ///< 接收深度个数
        real_t *deprcvs;            ///< 接收深度数组
    } D;
    /** 顶层和底层的边界条件 */
    struct {
        bool active;
        GRT_BOUND_TYPE topbound;    ///< 顶层边界条件
        GRT_BOUND_TYPE botbound;    ///< 底层边界条件
    } B;
    /** 波形时窗 */
    struct {
        bool active;
        size_t nt;                  ///< 时间采样点数
        real_t dt;                  ///< 时间采样间隔，s
        real_t zeta;                ///< 虚频率系数
        size_t upsample_n;          ///< 升采样倍数
        bool skipImagComps;         ///< 是否跳过虚频率补偿
    } N;
    /** 输出目录 */
    struct {
        bool active;
        char *s_output_dir;         ///< 格林函数输出目录
    } O;
    /** 计算频带及两端的半余弦窗 */
    struct {
        bool active;
        real_t freq1;               ///< 频带下限，Hz
        real_t freq2;               ///< 频带上限，Hz
        real_t taper_low;           ///< 低频端窗宽占频带宽度的比例
        real_t taper_high;          ///< 高频端窗宽占频带宽度的比例
    } H;
    /** 全区间自适应积分 */
    struct {
        bool active;
        real_t tol;                 ///< 归一化插值残差容差
    } A;
    /** 波数积分上限 */
    struct {
        bool active;
        real_t ampk;                ///< 频率项放大系数
        real_t k0;                  ///< 零频积分上限系数
        real_t vmin;                ///< 参考最小速度，km/s
    } K;
    /** 时间延迟 */
    struct {
        bool active;
        real_t delayT0;             ///< 零震中距的时间延迟，s
        real_t delayV0;             ///< 计算时间延迟的参考速度，km/s
        bool refFirstP;             ///< 是否以 P 波初至为参考
    } E;
    /** 波数积分过程的核函数文件 */
    struct {
        bool active;
        size_t *statsidxs;          ///< 输出核函数的频率下标
        size_t nstatsidxs;          ///< 频率下标个数
    } S;
    /** 震中距 */
    struct {
        bool active;
        char **s_rs;                ///< 输出路径中的震中距字符串
        real_t *rs;                 ///< 震中距数组
        size_t nr;                  ///< 震中距个数
    } R;
    /** 多线程 */
    struct {
        bool active;
        int nthreads;               ///< 线程数
    } P;
    /** 输出哪些震源的格林函数 */
    struct {
        bool active;
        bool doEX;                  ///< 是否输出爆炸源
        bool doVF;                  ///< 是否输出垂直单力源
        bool doHF;                  ///< 是否输出水平单力源
        bool doDC;                  ///< 是否输出双力偶源
    } G;
    /** 是否计算空间导数 */
    struct {
        bool active;
    } e;
    /** 静默输出 */
    struct {
        bool active;
    } s;
} GRT_MODULE_CTRL;

/** 释放结构体的内存 */
static void free_Ctrl(GRT_MODULE_CTRL *Ctrl){
    // M
    GRT_SAFE_FREE_PTR(Ctrl->M.s_modelpath);

    // D
    GRT_SAFE_FREE_PTR(Ctrl->D.depsrcs);
    GRT_SAFE_FREE_PTR(Ctrl->D.deprcvs);

    // O
    GRT_SAFE_FREE_PTR(Ctrl->O.s_output_dir);

    // R
    GRT_SAFE_FREE_PTR_ARRAY(Ctrl->R.s_rs, Ctrl->R.nr);
    GRT_SAFE_FREE_PTR(Ctrl->R.rs);

    // S
    GRT_SAFE_FREE_PTR(Ctrl->S.statsidxs);

    GRT_SAFE_FREE_PTR(Ctrl);
}

/** 打印使用说明 */
static void print_help(){
printf("\n"
"[grt greenfn] %s\n\n", GRT_VERSION);printf(
"    Compute the Green's Functions in Horizontally Layered\n"
"    Halfspace Model.\n"
"\n\n"
"The units of output Green's Functions for different sources are: \n"
"    + Explosion:     1e-20 cm/(dyne·cm)\n"
"    + Single Force:  1e-15 cm/(dyne)\n"
"    + Shear:         1e-20 cm/(dyne·cm)\n"
"\n\n"
"The components of Green's Functions are :\n"
"     +------+-----------------------------------------------+\n"
"     | Name |       Description (Source, Component)         |\n"
"     +------+-----------------------------------------------+\n"
"     | EXZ  | Explosion, Vertical Upward                    |\n"
"     | EXR  | Explosion, Radial Outward                     |\n"
"     | VFZ  | Vertical Downward Force, Vertical Upward      |\n"
"     | VFR  | Vertical Downward Force, Radial Outward       |\n"
"     | HFZ  | Horizontal Force, Vertical Upward             |\n"
"     | HFR  | Horizontal Force, Radial Outward              |\n"
"     | HFT  | Horizontal Force, Transverse Clockwise        |\n"
"     | DDZ  | 45° dip slip, Vertical Upward                 |\n"
"     | DDR  | 45° dip slip, Radial Outward                  |\n"
"     | DSZ  | 90° dip slip, Vertical Upward                 |\n"
"     | DSR  | 90° dip slip, Radial Outward                  |\n"
"     | DST  | 90° dip slip, Transverse Clockwise            |\n"
"     | SSZ  | Vertical strike slip, Vertical Upward         |\n"
"     | SSR  | Vertical strike slip, Radial Outward          |\n"
"     | SST  | Vertical strike slip, Transverse Clockwise    |\n"
"     +------+-----------------------------------------------+\n"
"\n"
"\n\n"
"Usage:\n"
"----------------------------------------------------------------\n"
"    grt greenfn -M<model> (-D<depsrc>/<deprcv> | -Ds<source> -Dr<receiver>) \n"
"        -N<nt>/<dt>[+w<zeta>][+n<fac>][+f]\n"
"        -R<r1>,<r2>[,...]|<r1>/<r2>/<dr>|<file>\n"
"        -O<outdir>     [-H[<f1>/<f2>][+l<low>][+h<high>]]\n"
"        [-A<tol>] [-E[p]<t0>[/<v0>]] \n"
"        [-K[+k<k0>][+s<ampk>][+v<vmin>]]\n"
"        [-P<nthreads>] [-Ge|v|h|s]  [-Bf|F|r|R|h|H]\n"
"        [-S[<i1>,<i2>,...]] [-e] [-s]\n"
"\n\n"
"Options:\n"
"----------------------------------------------------------------\n"
"    -M<model>    Filepath to 1D horizontally layered halfspace \n"
"                 model. The model file has 6 columns: \n"
"\n"
"         +-------+----------+----------+-------------+----+----+\n"
"         | H(km) | Vp(km/s) | Vs(km/s) | Rho(g/cm^3) | Qp | Qs |\n"
"         +-------+----------+----------+-------------+----+----+\n"
"\n"
"         The 1st column H is the layer thickness. \n"
"         For compatibility, if the \"thickness\" of the first layer \n"
"         set 0.0, then the first column will be the layer top depth, \n"
"         which must be in an ascending order.\n"
"         The number of layers are unlimited.\n"
"\n"
"    -D<depsrc>/<deprcv>\n"
"                 <depsrc>: source depth (km).\n"
"                 <deprcv>: receiver depth (km).\n"
"                 Mutually exclusive with -Ds/-Dr.\n"
"\n"
"    -Ds<source>  Source depth list (km), same syntax as -R:\n"
"                 + z1,z2[,...]\n"
"                 + z1/z2/dz\n"
"                 + <file> (one depth per line)\n"
"                 Must be paired with -Dr.\n"
"\n"
"    -Dr<receiver>\n"
"                 Receiver depth list (km), same syntax as -Ds.\n"
"                 Must be paired with -Ds.\n"
"\n"
"    -N<nt>/<dt>[+w<zeta>][+n<fac>][+f]\n"
"                 <nt>:   number of points. (NOT requires 2^n).\n"
"                 <dt>:   time interval (secs). \n"
"                 +w<zeta>: define the coefficient of imaginary \n"
"                           frequency wI=zeta*PI/T, where T=nt*dt.\n"
"                           Default zeta=%.1f.\n", GRT_GREENFN_N_ZETA); printf(
"                 +n<fac>:  upsampling factor (integer)\n"
"                           i.e.  nt <-- nt * <fac>\n"
"                                 dt <-- dt / <fac>\n"
"                           and calculated frequencies stay unchanged.\n"
"                 +f:       skip the amplitude compensation from \n"
"                           imaginary frequency.\n"
"\n"
"    -R<r1>,<r2>[,...]|<r1>/<r2>/<dr>|<file>\n"
"                 Multiple epicentral distances (km), support three ways:\n"
"                 + <r1>,<r2>[,...]: separated by comma.\n"
"                 + <r1>/<r2>/<dr>:  equal distance <dr> within [r1,r2].\n"
"                 + <file>: each line contains a distance value.\n"
"                   Values must be strictly ascending.\n"
"\n"
"    -O<outdir>   Directory path for saving output.\n"
"                 The model file is also copied into <outdir>.\n"
"\n"
"    -H[<f1>/<f2>][+l<low>][+h<high>]\n"
"                 Select the frequency range in Hz (default: all).\n"
"                 <f1>: lower frequency, %.1f selects zero.\n", GRT_GREENFN_H_FREQ1); printf(
"                 <f2>: upper frequency, %.1f selects Nyquist.\n", GRT_GREENFN_H_FREQ2); printf(
"                 Zero-phase half-cosine tapers as fractions of the band width:\n"
"                 +l<low>:  low-frequency end (default: 0).\n"
"                 +h<high>: high-frequency end (default: %.2f).\n", GRT_GREENFN_H_TAPER_HIGH); printf(
"                 Each fraction must be in [0, 1]. Use +h0 to disable the default taper.\n"
"\n"
"    -A<tol>      Positive tolerance for adaptive wavenumber sampling (default %g).\n", GRT_GREENFN_A_TOL); printf(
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
"    -K[+k<k0>][+s<ampk>][+v<vmin>]\n"
"                 Set the upper limit of wavenumber integration.\n"
"                 kmax = sqrt((<k0>*PI/hs)^2 + (<ampk>*w/<vmin>)^2),\n"
"                 where hs = max(abs(depsrc-deprcv), %.1f).\n", GRT_MIN_DEPTH_GAP_SRC_RCV); printf(
"                 <k0>    Zero-frequency coefficient (default: %.1f).\n", GRT_GREENFN_K_K0); printf(
"                 <ampk>  Amplification factor (default: %.2f).\n", GRT_GREENFN_K_AMPK); printf(
"                 <vmin>  Reference velocity in km/s. Omit to use\n"
"                         the minimum model velocity, bounded below by %.1f km/s.\n", GRT_GREENFN_K_VMIN); printf(
"\n"
"    -P<n>        Number of threads. Default use all cores.\n"
"\n"
"    -Ge|v|h|s\n"
"                 Designed to choose which kind of source's Green's \n"
"                 functions will be computed, default is all (-Gevhs). \n"
"                 <e>: Explosion (EX)\n"
"                 <v>: Vertical Force (VF)\n"
"                 <h>: Horizontal Force (HF)\n"
"                 <s>: Shear (DC)\n"
"\n"
"    -Bf|F|r|R|h|H\n"
"                 Boundary condition of top layer (lowercase) and\n"
"                 bottom layer (uppercase).\n"
"                 f|F: Free boundary.\n"
"                 r|R: Rigid boundary.\n"
"                 h|H: Halfspace.\n"
"\n"
"    -S[<i1>,<i2>,...]\n"
"                 Select frequency indices (0 <= i <= nt/2).\n"
"                 Omit indices for all computed frequencies.\n"
"                 Save kernels by wavenumber under <outdir>_grtstats/.\n"
"                 K_<index>_<freq>   Original kernels.\n"
"                 mK_<index>_<freq>  Residual kernels after DCM subtraction\n"
"                                    (equal source and receiver depths only).\n"
"                 With -e, save depth derivatives instead.\n"
"                 Ignored for multiple depths.\n"
"\n"
"    -e           Compute the spatial derivatives, ui_z and ui_r,\n"
"                 of displacement u. In filenames, prefix \"r\" means \n"
"                 ui_r and \"z\" means ui_z. The units of derivatives\n"
"                 for different sources are: \n"
"                 + Explosion:     1e-25 /(dyne·cm)\n"
"                 + Single Force:  1e-20 /(dyne)\n"
"                 + Shear:         1e-25 /(dyne·cm)\n"
"\n"
"    -s           Silence all outputs.\n"
"\n"
"    -h           Display this help message.\n"
"\n\n"
"Examples:\n"
"----------------------------------------------------------------\n"
"    grt greenfn -Mmilrow -N1000/0.01 -D2/0 -Ores -R2,4,6,8,10\n"
"\n\n\n"
);

}

/** 解析命令行参数 */
static void getopt_from_command(GRT_MODULE_CTRL *Ctrl, int argc, char **argv){
    // 设置默认参数
    Ctrl->B.topbound = GRT_BOUND_FREE;
    Ctrl->B.botbound = GRT_BOUND_HALFSPACE;

    Ctrl->N.zeta = GRT_GREENFN_N_ZETA;
    Ctrl->N.upsample_n = GRT_GREENFN_N_UPSAMPLE;
    Ctrl->H.freq1 = GRT_GREENFN_H_FREQ1;
    Ctrl->H.freq2 = GRT_GREENFN_H_FREQ2;
    Ctrl->H.taper_high = GRT_GREENFN_H_TAPER_HIGH;
    Ctrl->K.k0 = GRT_GREENFN_K_K0;
    Ctrl->A.tol = GRT_GREENFN_A_TOL;
    Ctrl->K.ampk = GRT_GREENFN_K_AMPK;
    Ctrl->G.doEX = GRT_GREENFN_G_EX;
    Ctrl->G.doVF = GRT_GREENFN_G_VF;
    Ctrl->G.doHF = GRT_GREENFN_G_HF;
    Ctrl->G.doDC = GRT_GREENFN_G_DC;

    int opt;
    while ((opt = getopt(argc, argv, ":M:D:B:N:O:H:A:E:K:R:S::P:G:esh")) != -1) {
        switch (opt) {
            // 模型路径，其中每行分别为
            //      厚度(km)  Vp(km/s)  Vs(km/s)  Rho(g/cm^3)  Qp   Qs
            // 互相用空格隔开即可
            case 'M':
                Ctrl->M.active = true;
                Ctrl->M.s_modelpath = strdup(optarg);
                break;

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

            // 顶层和底层的边界条件  -Bf|F|r|R|h|H
            case 'B':
                Ctrl->B.active = true;
                if(strlen(optarg) == 0 || strlen(optarg) > 2){
                    GRTBadOptionError(B, "");
                }
                for(size_t i = 0; i < strlen(optarg); ++i) {
                    switch(optarg[i]) {
                        case 'f': Ctrl->B.topbound = GRT_BOUND_FREE; break;
                        case 'r': Ctrl->B.topbound = GRT_BOUND_RIGID; break;
                        case 'h': Ctrl->B.topbound = GRT_BOUND_HALFSPACE; break;
                        case 'F': Ctrl->B.botbound = GRT_BOUND_FREE; break;
                        case 'R': Ctrl->B.botbound = GRT_BOUND_RIGID; break;
                        case 'H': Ctrl->B.botbound = GRT_BOUND_HALFSPACE; break;
                        default:
                            GRTBadOptionError(B, "unsupported -B%s.", optarg);
                    }
                }
                break;

            // 点数,采样间隔,虚频率 -Nnt/dt[+w<zeta>][+n<scale>][+f]
            case 'N':
                Ctrl->N.active = true;
                {
                    char *string = strdup(optarg);
                    char *token = strtok(string, "+");
                    if(2 != sscanf(token, "%zu/%lf", &Ctrl->N.nt, &Ctrl->N.dt)){
                        GRTBadOptionError(N, "");
                    };
                    if(Ctrl->N.nt <= 0 || Ctrl->N.dt <= 0.0){
                        GRTBadOptionError(N, "Nonpositive value in -N is not supported.");
                    }

                    // 处理 + 号指令
                    token = strtok(NULL, "+");
                    while(token != NULL){
                        switch (token[0]){
                            case 'n':
                                if(1 != sscanf(token+1, "%zu", &Ctrl->N.upsample_n)){
                                    GRTBadOptionError(N, "");
                                }
                                if(Ctrl->N.upsample_n <= 0){
                                    GRTBadOptionError(N, "+%s need positive integer, but get (%zu).", token, Ctrl->N.upsample_n);
                                }
                                break;

                            case 'w':
                                if(1 != sscanf(token+1, "%lf", &Ctrl->N.zeta)){
                                    GRTBadOptionError(N, "");
                                }
                                if(Ctrl->N.zeta <= 0.0){
                                    GRTBadOptionError(N, "+%s need positive float, but get (%lf).", token, Ctrl->N.zeta);
                                }
                                break;

                            case 'f':
                                Ctrl->N.skipImagComps = true;
                                break;

                            default:
                                GRTBadOptionError(N, "+%s is not supported.", token);
                                break;
                        }

                        token = strtok(NULL, "+");
                    }

                    GRT_SAFE_FREE_PTR(string);
                }

                break;

            // 输出路径 -Ooutput_dir
            case 'O':
                Ctrl->O.active = true;
                Ctrl->O.s_output_dir = strdup(optarg);
                break;

            // 计算频带及两端的半余弦窗 -H[<f1>/<f2>][+l<low>][+h<high>]
            case 'H':
                Ctrl->H.active = true;
                {
                    const char *p = optarg;
                    int nread;
                    if(*p != '+'){
                        if(sscanf(p, "%lf/%lf%n", &Ctrl->H.freq1, &Ctrl->H.freq2, &nread) != 2){
                            GRTBadOptionError(H, "Expected f1/f2.");
                        }
                        p += nread;
                    }

                    // 可只设置窗宽，保留默认的全频带
                    while(*p){
                        char side;
                        real_t ratio;
                        if(sscanf(p, "+%c%lf%n", &side, &ratio, &nread) != 2 || (side != 'l' && side != 'h')){
                            GRTBadOptionError(H, "Expected +l<low> or +h<high>.");
                        }
                        if(!(ratio >= 0.0 && ratio <= 1.0)){
                            GRTBadOptionError(H, "Taper ratio +%c must be in [0, 1].", side);
                        }
                        if(side == 'l'){
                            Ctrl->H.taper_low = ratio;
                        } else {
                            Ctrl->H.taper_high = ratio;
                        }
                        p += nread;
                    }
                }
                break;

            // 自适应波数采样容差 -A<tol>
            case 'A':
                Ctrl->A.active = true;
                {
                    char *end;
                    Ctrl->A.tol = strtod(optarg, &end);
                    if(*end != '\0' || !(Ctrl->A.tol > 0.0) || !isfinite(Ctrl->A.tol)){
                        GRTBadOptionError(A, "The adaptive sampling tolerance must be positive and finite.");
                    }
                }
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

            // 波数积分相关变量 -K[+k<k0>][+s<ampk>][+v<vmin>]
            case 'K':
                Ctrl->K.active = true;
                {
                    char *line = strdup(optarg);
                    char *token = strtok(line, "+");
                    while(token != NULL){
                        switch(token[0]) {
                            case 'k':
                                if(1 != sscanf(token+1, "%lf", &Ctrl->K.k0)){
                                    GRTBadOptionError(K+k, "");
                                }
                                if(Ctrl->K.k0 < 0.0){
                                    GRTBadOptionError(K, "Can't set negative k0(%f).", Ctrl->K.k0);
                                }
                                break;

                            case 's':
                                if(1 != sscanf(token+1, "%lf", &Ctrl->K.ampk)){
                                    GRTBadOptionError(K+s, "");
                                }
                                if(Ctrl->K.ampk < 0.0){
                                    GRTBadOptionError(K, "Can't set negative ampk(%f).", Ctrl->K.ampk);
                                }
                                break;

                            case 'v':
                                if(1 != sscanf(token+1, "%lf", &Ctrl->K.vmin)){
                                    GRTBadOptionError(K+v, "");
                                }
                                if(Ctrl->K.vmin <= 0.0){
                                    GRTBadOptionError(K, "Illegal vmin (%f).", Ctrl->K.vmin);
                                }
                                break;

                            default:
                                GRTBadOptionError(K, "-K+%s is not supported.", token);
                                break;
                        }

                        token = strtok(NULL, "+");
                    }

                    GRT_SAFE_FREE_PTR(line);
                }
                break;

            // 不打印在终端
            case 's':
                Ctrl->s.active = true;
                break;

            // 震中距数组，-R<r1>,<r2>[,...]|<r1>/<r2>/<dr>|<file>
            case 'R':
                Ctrl->R.active = true;
                Ctrl->R.rs = grt_parse_real_array(optarg, &Ctrl->R.nr, &Ctrl->R.s_rs, 'R');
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

            // 选择要计算的格林函数 -Ge|v|h|s
            case 'G':
                Ctrl->G.active = true;
                // 先全部置否
                Ctrl->G.doEX = Ctrl->G.doVF = Ctrl->G.doHF = Ctrl->G.doDC = false;
                for(size_t i = 0; i < strlen(optarg); ++i){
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

            // 输出波数积分中间文件，-S[i1,i2,...]
            case 'S':
                Ctrl->S.active = true;
                for(const char *p = optarg; p != NULL; ){
                    char *end;
                    long idx = strtol(p, &end, 10);
                    if(end == p || idx < 0 || (*end != '\0' && *end != ',')){
                        GRTBadOptionError(S, "Expected comma-separated nonnegative frequency indices.");
                    }
                    Ctrl->S.statsidxs = GRT_SAFE_REALLOC(Ctrl->S.statsidxs, sizeof(size_t) * (Ctrl->S.nstatsidxs + 1));
                    Ctrl->S.statsidxs[Ctrl->S.nstatsidxs++] = (size_t)idx;
                    p = (*end == ',') ? end + 1 : NULL;
                }
                break;

            // 是否计算位移空间导数
            case 'e':
                Ctrl->e.active = true;
                break;

            GRT_Common_Options_in_Switch((char)(optopt));
        }
    } // END get options

    // 检查必须设置的参数是否有设置
    GRTCheckOptionSet(argc > 1);
    GRTCheckOptionActive(Ctrl, M);
    GRTCheckOptionActive(Ctrl, N);
    GRTCheckOptionActive(Ctrl, R);
    GRTCheckOptionActive(Ctrl, O);

    // -S 可以出现在 -N 之前，在采样点数确定后检查频率下标上限
    for(size_t i = 0; i < Ctrl->S.nstatsidxs; ++i){
        if(Ctrl->S.statsidxs[i] > Ctrl->N.nt / 2){
            GRTBadOptionError(S, "Frequency index %zu exceeds nt/2 (%zu).", Ctrl->S.statsidxs[i], Ctrl->N.nt / 2);
        }
    }

    // 先确定连续频带，奇数采样点时上限仍取理论奈奎斯特频率
    real_t nyquist = 0.5 / Ctrl->N.dt;
    Ctrl->H.freq1 = GRT_MAX(0.0, Ctrl->H.freq1);
    if(Ctrl->H.freq2 < 0.0 || Ctrl->H.freq2 > nyquist){
        Ctrl->H.freq2 = nyquist;
    }
    if(!(Ctrl->H.freq1 <= Ctrl->H.freq2)){
        GRTBadOptionError(H, "The lower frequency exceeds the available upper frequency.");
    }

    // 成对深度选项 -D 与分别指定深度的 -Ds/-Dr 不能混用
    if(Ctrl->D.active && (Ctrl->D.s_active || Ctrl->D.r_active)){
        GRTRaiseError("Options -D and -Ds/-Dr are mutually exclusive.");
    }

    // 分别指定深度时，源深度和接收深度必须同时给出
    if(Ctrl->D.s_active != Ctrl->D.r_active){
        GRTRaiseError("Options -Ds and -Dr must be set together.");
    }

    // 至少需要一种深度设置方式
    if(!Ctrl->D.active && !Ctrl->D.s_active && !Ctrl->D.r_active){
        GRTRaiseError("Depth option required: -D<depsrc>/<deprcv> or -Ds... -Dr...");
    }
    Ctrl->D.active = true;

}

/** 建立输出目录并保存模型副本和命令 */
static void prepare_greenfn_output(const GRT_MODULE_CTRL *Ctrl, const MODEL1D *mod1d, int argc, char **argv)
{
    // 建立保存目录
    GRTCheckMakeDir(Ctrl->O.s_output_dir);
    grt_check_greenfn_output_dir(Ctrl->O.s_output_dir, mod1d->modelname);

    // 在目录中保留模型文件副本，便于后续流程取用
    char *model_copy = NULL;
    GRT_SAFE_ASPRINTF(&model_copy, "%s/%s", Ctrl->O.s_output_dir, mod1d->modelname);
    grt_copy_file(Ctrl->M.s_modelpath, model_copy);
    GRT_SAFE_FREE_PTR(model_copy);

    // 在目录中保留命令
    char *dummy = NULL;
    GRT_SAFE_ASPRINTF(&dummy, "%s/command", Ctrl->O.s_output_dir);
    FILE *fp = GRTCheckOpenFile(dummy, "a");
    fprintf(fp, GRT_MAIN_COMMAND " ");  // 主程序名
    for(int i = 0; i < argc; ++i){
        fprintf(fp, "%s ", argv[i]);
    }
    fprintf(fp, "\n");
    fclose(fp);
    GRT_SAFE_FREE_PTR(dummy);
}

/**
 * 准备虚频率、频率范围和频谱数组
 * grn->freqs 由本函数 malloc，调用方负责释放；grn->rs 借用调用方指针
 * 不分配 u/uiz/uir，不处理 stats 路径
 */
static void prepare_grn_spec(
    size_t nr, real_t *rs,
    size_t nt, real_t dt, real_t zeta,
    real_t freq1, real_t freq2,
    bool calc_upar, GRNSPEC *grn)
{
    real_t winT = nt * dt;
    real_t wI = zeta * PI / winT;

    size_t nf = nt / 2 + 1;
    real_t df = 1.0 / winT;
    real_t *freqs = GRT_SAFE_MALLOC(nf * sizeof(real_t));
    for(size_t i = 0; i < nf; ++i){
        freqs[i] = i * df;
    }

    size_t nf1 = ceil(freq1 / df - 1e-8);
    size_t nf2 = GRT_MIN(floor(freq2 / df + 1e-8), nf - 1);
    if(nf1 > nf2){
        GRTBadOptionError(H, "No frequency samples lie in the requested range.");
    }

    memset(grn, 0, sizeof(*grn));
    grn->nf = nf;
    grn->freqs = freqs;
    grn->nf1 = nf1;
    grn->nf2 = nf2;
    grn->nr = nr;
    grn->rs = rs;
    grn->wI = wI;
    grn->calc_upar = calc_upar;
}

/** 计算一个震源深度和台站深度组合的格林函数 */
static void compute_greenfn_one(GRT_MODULE_CTRL *Ctrl, MODEL1D *mod1d, real_t depsrc, real_t deprcv)
{
    // 液体层内仅允许爆炸源，保留其他深度的震源选项
    bool solid_src = !mod1d->isLiquid[mod1d->isrc];
    GRNSPEC grn_storage = {0};
    GRNSPEC *grn = &grn_storage;
    prepare_grn_spec(
        Ctrl->R.nr, Ctrl->R.rs,
        Ctrl->N.nt, Ctrl->N.dt, Ctrl->N.zeta,
        Ctrl->H.freq1, Ctrl->H.freq2,
        Ctrl->e.active, grn);

    real_t df = 1.0 / (Ctrl->N.nt * Ctrl->N.dt);

    // -S 未指定索引时默认输出所有频率
    if(Ctrl->S.active && Ctrl->S.statsidxs == NULL){
        Ctrl->S.nstatsidxs = grn->nf;
        Ctrl->S.statsidxs = GRT_SAFE_REALLOC(Ctrl->S.statsidxs, sizeof(size_t)*(Ctrl->S.nstatsidxs));
        for(size_t i = 0; i < Ctrl->S.nstatsidxs; ++i){
            Ctrl->S.statsidxs[i] = i;
        }
    }

    // 波数积分中间文件输出目录
    char *statsdir = NULL;
    if(Ctrl->S.active){
        GRT_SAFE_ASPRINTF(&statsdir, "%s_grtstats", Ctrl->O.s_output_dir);

        // 建立保存目录
        GRTCheckMakeDir(statsdir);
        GRT_SAFE_ASPRINTF(&statsdir, "%s/%s_%g_%g",
            statsdir, mod1d->modelname, depsrc, deprcv);
        GRTCheckMakeDir(statsdir);
    }

    grt_grnspec_allocate_u(grn);
    grn->statsstr = statsdir;
    grn->nstatsidxs = Ctrl->S.nstatsidxs;
    grn->statsidxs = Ctrl->S.statsidxs;

    //==============================================================================
    // 计算格林函数
    real_t vmin = (Ctrl->K.vmin > 0.0) ? Ctrl->K.vmin : GRT_MAX(mod1d->minV, GRT_GREENFN_K_VMIN);
    grt_integ_grn_spec(mod1d, grn, Ctrl->K.k0, Ctrl->K.ampk, vmin, Ctrl->A.tol, !Ctrl->s.active);
    grt_grnspec_taper(grn, Ctrl->H.freq1, Ctrl->H.freq2, Ctrl->H.taper_low, Ctrl->H.taper_high);
    //==============================================================================

    // 使用fftw3做反傅里叶变换，并保存到 SAC
    // 其中考虑了升采样倍数
    FFTW_HOLDER *fh = grt_create_fftw_holder_C2R_1D(Ctrl->N.nt*Ctrl->N.upsample_n, Ctrl->N.dt/Ctrl->N.upsample_n, grn->nf, df);

    // 建立 SAC 文件原型，包含必要的头变量
    SACHEAD refhead = new_sac_head(fh->dt, fh->nt, 0);

    // 发震时刻作为参考时刻
    refhead.o = 0.0;
    refhead.iztype = IO;
    // 记录震源和台站深度
    refhead.evdp = depsrc; // km
    refhead.stel = (-1.0)*deprcv*1e3; // m
    // 写入虚频率
    GRT_SACHEAD_SET_IMAG_FREQ(&refhead, grn->wI);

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
    real_t *begintimes = GRT_SAFE_CALLOC(grn->nr, sizeof(real_t));
    char **outputdirs = GRT_SAFE_CALLOC(grn->nr, sizeof(char *));
    for(size_t ir = 0; ir < Ctrl->R.nr; ++ir){
        real_t dist = Ctrl->R.rs[ir];

        outputdirs[ir] = NULL;
        GRT_SAFE_ASPRINTF(&outputdirs[ir], "%s/%s_%g_%g_%s",
            Ctrl->O.s_output_dir, mod1d->modelname,
            depsrc, deprcv, Ctrl->R.s_rs[ir]);

        // 计算理论走时
        travtPS[ir][0] = grt_compute_travt1d(mod1d->Thk, mod1d->Va, mod1d->n, mod1d->isrc, mod1d->ircv, dist);
        travtPS[ir][1] = grt_compute_travt1d(mod1d->Thk, mod1d->Vb, mod1d->n, mod1d->isrc, mod1d->ircv, dist);

        // 时间延迟
        {
            real_t delayT = 0.0;
            if (! Ctrl->E.refFirstP){
                delayT = Ctrl->E.delayT0;
                if(Ctrl->E.delayV0 > 0.0){
                    delayT += hypot(dist, deprcv - depsrc) / Ctrl->E.delayV0;
                }
            } else {
                delayT = Ctrl->E.delayT0 + travtPS[ir][0];
            }
            begintimes[ir] = delayT;
        }
    }

    // 反傅里叶变换后保存到SAC文件
    grt_grnspec_save_waveforms(
        &refhead, grn, travtPS, begintimes, outputdirs, fh,
        "ZRT", Ctrl->N.skipImagComps, Ctrl->G.doEX, solid_src && Ctrl->G.doVF, solid_src && Ctrl->G.doHF, solid_src && Ctrl->G.doDC);

    // 输出警告：当震源位于液体层中时，仅允许计算爆炸源对应的格林函数
    if(!solid_src){
        GRTRaiseWarning(
            "The source is located in the liquid layer, "
            "therefore only the Green's functions for the explosion source will be computed.\n");
    }

    // 释放内存
    grt_grnspec_free_u(grn);
    GRT_SAFE_FREE_PTR(grn->freqs);
    GRT_SAFE_FREE_PTR(travtPS);
    GRT_SAFE_FREE_PTR(begintimes);
    grt_destroy_fftw_holder(fh);
    GRT_SAFE_FREE_PTR_ARRAY(outputdirs, grn->nr);

    GRT_SAFE_FREE_PTR(statsdir);
}

/** 子模块主函数 */
int greenfn_main(int argc, char **argv) {
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));

    getopt_from_command(Ctrl, argc, argv);

    bool multi_depth = (Ctrl->D.ndepsrc > 1) || (Ctrl->D.ndeprcv > 1);
    if(Ctrl->S.active && multi_depth){
        GRTRaiseWarning("-S is ignored for multi-depth Green's function computation.");
        Ctrl->S.active = false;
    }

    for(size_t is = 0; is < Ctrl->D.ndepsrc; ++is){
        real_t depsrc = Ctrl->D.depsrcs[is];
        for(size_t ir = 0; ir < Ctrl->D.ndeprcv; ++ir){
            real_t deprcv = Ctrl->D.deprcvs[ir];
            MODEL1D *mod1d = grt_read_mod1d_from_file(Ctrl->M.s_modelpath, depsrc, deprcv, true, false);
            grt_set_mod1d_boundary(mod1d, Ctrl->B.topbound, Ctrl->B.botbound);
            if(is == 0 && ir == 0){
                prepare_greenfn_output(Ctrl, mod1d, argc, argv);
            }
            compute_greenfn_one(Ctrl, mod1d, depsrc, deprcv);
            grt_free_mod1d(mod1d);
        }
    }

    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}
