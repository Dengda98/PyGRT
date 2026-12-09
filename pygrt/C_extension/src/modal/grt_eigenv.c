/**
 * @file   grt_eigenv.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-05
 * 
 *     求解Rayleigh波和Love波的相速度频散
 * 
 */

#include "grt.h"



/** 该子模块的参数控制结构体 */
typedef struct {
    /** 输入模型 */
    struct {
        bool active;
        char *s_modelpath;        ///< 模型路径
        MODEL1D *mod1d;         ///< 模型结构体指针
    } M;
    /** 顶底边界 */
    struct {
        bool active;
        GRT_BOUND_TYPE topbound;  ///< 顶界面条件
        GRT_BOUND_TYPE botbound;  ///< 底界面条件
    } B;
    /** 相速度搜索区间 */
    struct {
        bool active;
        real_t cmin;  ///< 相速度下限
        real_t cmax;  ///< 相速度上限
    } V;
    /* 相速度频散结果输出路径 */
    struct {
        bool active;
        char *s_phasepath;
    } C;
    /* 频散类型 */
    struct {
        bool active;
        DISPER_TYPE wtype;
    } S;
    /* 最大阶数 */
    struct {
        bool active;
        size_t nmode;
    } N;
    /* 频率范围 */
    struct {
        bool active;
        real_t *freqs;
        size_t nf;
    } F;
    /** 输出久期函数 */
    struct {
        bool active;
        bool manual_crange;
        real_t cmin;
        real_t cmax;
        bool manual_iref;
        size_t iref;
    } X;
    /* 零点阈值 */
    struct {
        bool active;
        real_t satol;
        real_t uniform_dc;
        real_t cgap;
        real_t rtol;
        real_t vgap;
    } T;    
    /** 多线程 */
    struct {
        bool active;
        int nthreads; ///< 线程数
    } P;
    /** 强制使用 GRT */
    struct {
        bool active;
    } G;
    /** -I 为优化算法补建 GRT 参考层，I 已用于复数宏 */
    struct {
        bool active;
    } Iref;
    /* 静默输出 */
    struct {
        bool active;
    } s;
} GRT_MODULE_CTRL;


/** 释放结构体的内存 */
static void free_Ctrl(GRT_MODULE_CTRL *Ctrl){
    // M
    GRT_SAFE_FREE_PTR(Ctrl->M.s_modelpath);
    grt_free_mod1d(Ctrl->M.mod1d);
    // C
    GRT_SAFE_FREE_PTR(Ctrl->C.s_phasepath);
    // F
    GRT_SAFE_FREE_PTR(Ctrl->F.freqs);

    GRT_SAFE_FREE_PTR(Ctrl);
}


/** 打印使用说明 */
static void print_help(){
printf("\n"
"[grt eigenv] %s\n\n", GRT_VERSION);printf(
"    Compute eigenvalues (dispersion) of surface waves.\n"
"    Both wave types use Fast Delta Matrix secular functions by default\n"
"    in solid models. The default Love-wave search also uses\n"
"    Sturm-Liouville node counts to determine how many zeros lie in each\n"
"    interval, then refines the zeros of the same secular function.\n"
"    Models with fluids use the GRT secular function.\n"
"\n\n"
"Usage:\n"
"---------------------------------------------------------------------\n"
"    grt eigenv -M<model> -C<path> -SR|L -F<f1>[/<f2>/<df>][+p]\n"
"         [-N[<max_order>]] [-X<freq>[+c<cmin>/<cmax>][+i<iref>]] \n"
"         [-T[+t<tol>][+c<cgap>][+r<thrd>][+v<vgap>][+u<dc>]] \n"
"         [-Bf|F|r|R|h|H] [-V<cmin>/<cmax>] [-G] [-I] [-P<nthreads>] [-s] [-h]\n"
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
"    -C<path>    Dispersion result file (.nc format)\n"
"\n"
"    -SR|L       Surface wave type:\n"
"                + R: Rayleigh wave\n"
"                + L: Love wave\n"
"\n"
"    -F<f1>[/<f2>/<df>][+p]\n"
"                Set the frequency points.\n"
"                <f1>: start frequency (Hz)\n"
"                <f2>: end frequency (Hz)\n"
"                <df>: frequency interval (Hz)\n"
"                + If set -F<f1>, means set only one point. \n"
"                + If add +p at the end, <f1>, <f2>\n"
"                  and <df> will be period (sec).\n"
"\n"
"    -N[<max_order>]\n"
"                Set the max order of roots at each frequency,\n"
"                0 means fundamental mode.\n"
"                + If -N is not given, equal to -N0.\n"
"                + If set an empty -N, means find all roots\n"
"                  as much as possible.\n"
"\n"
"    -X<freq>[+c<cmin>/<cmax>][+i<iref>]\n"
"                Output secular function samples at <freq> over [<cmin>, <cmax>].\n"
"                Halfspace wave speeds limit the sampling range.\n"
"                +i specifies a GRT reference layer. Add -G with +i for solid models.\n"
"                Omit -F and -C.\n"
"\n"
"    -T[+t<tol>][+c<cgap>][+r<thrd>][+v<vgap>][+u<dc>] \n"
"                +v applies only to GRT.\n"
"                set some control parameters in root searching,\n"
"                e.g. -T+t3+c7\n"
"                + t<tol>: tolerance (10^{-<tol>}) for adaptive sampling,\n"
"                          default is %.1f for Fast Delta Matrix, %.1f for GRT.\n", -log10(GRT_EIGENV_DELTA_SATOL), -log10(GRT_EIGENV_SATOL)); printf(
"                + c<cgap>: min gap (10^{-<cgap>} km/s) between different\n"
"                           roots at the same frequency, default is %.1f\n"
"                           for Fast Delta Matrix searches and %.1f for GRT.\n", -log10(GRT_EIGENV_DELTA_CGAP), -log10(GRT_EIGENV_CGAP)); printf(
"                + r<thrd>: amplitude threshold (10^{-<thrd>}) to identify\n"
"                           a GRT root, default is %.1f\n", - log10(GRT_EIGENV_RTOL)); printf(
"                           also used to accept a reference layer with -I.\n"
"                + v<vgap>: min gap (10^{-<vgap>} km/s) between root\n"
"                           and layer velocity, default is %.1f\n", - log10(GRT_EIGENV_VGAP)); printf(
"                + u<dc>: searching step (10^{-<dc>} km/s) for\n"
"                         fixed-interval searching and -X output. For Fast\n"
"                         Delta Matrix, fixed sampling uses sign changes\n"
"                         to bracket roots for both wave types.\n"); printf(
"\n"
"    -Bf|F|r|R|h|H\n"
"                 Boundary condition of top layer (lowercase) and\n"
"                 bottom layer (uppercase).\n"
"                 f|F: Free boundary.\n"
"                 r|R: Rigid boundary.\n"
"                 h|H: Halfspace.\n"
"                 Requires an all-solid model.\n"
"\n"
"    -V<cmin>/<cmax>\n"
"                 Phase-velocity search range (km/s).\n"
"                 Required when neither boundary is a halfspace.\n"

"\n"
"    -G           Use the GRT secular function for either wave type.\n"
"                 Models with fluids automatically use GRT.\n"
"\n"
"    -I           Build and save GRT reference-layer indices (NetCDF ciref)\n"
"                 for stable eigenfunction propagation in complex models.\n"
"                 Only applies to optimized searches; GRT searches always\n"
"                 save indices, including automatic fallback for fluids.\n"
"                 Try the closest lower layer velocity first; use -T+r\n"
"                 to control acceptance before falling back to a layer scan.\n"
"                 eigenfn/modsum rebuild missing indices when needed.\n"
"\n"
"    -P<n>        Number of threads. Default use all cores.\n"
"\n"
"    -s           Silence all outputs.\n"
"\n"
"    -h           Display this help message.\n"
"\n\n"
"Examples:\n"
"----------------------------------------------------------------\n"
"    grt eigenv -Mmod -F0/100/0.5 -SR -N -Cphase_R.nc\n"
"\n\n\n"
);
}


/** 从命令行中读取选项，处理后记录到全局变量中 */
static void getopt_from_command(GRT_MODULE_CTRL *Ctrl, int argc, char **argv){
    // 先为个别参数设置非0初始值
    Ctrl->B.topbound = GRT_BOUND_FREE;
    Ctrl->B.botbound = GRT_BOUND_HALFSPACE;
    Ctrl->T.rtol = GRT_EIGENV_RTOL;
    Ctrl->T.vgap = GRT_EIGENV_VGAP;

    int opt;
    while ((opt = getopt(argc, argv, ":M:C:S:N::F:X:T:P:B:V:GIsh")) != -1) {
        switch(opt) {
            // 顶底边界，-Bf|F|r|R|h|H
            case 'B':
                Ctrl->B.active = true;
                for(char *p = optarg; *p != '\0'; ++p){
                    switch(*p){
                        case 'f': Ctrl->B.topbound = GRT_BOUND_FREE; break;
                        case 'r': Ctrl->B.topbound = GRT_BOUND_RIGID; break;
                        case 'h': Ctrl->B.topbound = GRT_BOUND_HALFSPACE; break;
                        case 'F': Ctrl->B.botbound = GRT_BOUND_FREE; break;
                        case 'R': Ctrl->B.botbound = GRT_BOUND_RIGID; break;
                        case 'H': Ctrl->B.botbound = GRT_BOUND_HALFSPACE; break;
                        default: GRTBadOptionError(B, "unsupported -B%s.", optarg);
                    }
                }
                break;

            // 相速度搜索范围，-V<cmin>/<cmax>
            case 'V':
                Ctrl->V.active = true;
                if(2 != sscanf(optarg, "%lf/%lf", &Ctrl->V.cmin, &Ctrl->V.cmax)){
                    GRTBadOptionError(V, "");
                }
                break;

            // 模型路径，其中每行分别为 
            //      厚度(km)  Vp(km/s)  Vs(km/s)  Rho(g/cm^3)  Qp   Qs
            // 互相用空格隔开即可
            case 'M':
                Ctrl->M.active = true;
                Ctrl->M.s_modelpath = strdup(optarg);
                break;

            // -C<path>
            case 'C':
                Ctrl->C.active = true;
                Ctrl->C.s_phasepath = strdup(optarg);
                break;
            
            // -S[R|L]
            case 'S':
                Ctrl->S.active = true;
                {
                    char x;
                    if(1 != sscanf(optarg, "%c", &x)){
                        GRTBadOptionError(S, "");
                    }
                    if(x == 'R'){
                        Ctrl->S.wtype = GRT_DISPERSION_RAYL;
                    }
                    else if(x == 'L'){
                        Ctrl->S.wtype = GRT_DISPERSION_LOVE;
                    }
                    else {
                        GRTBadOptionError(S, "only support -SR and -SL.");
                    }
                }
                break;

            // -N<max_mode>
            case 'N':
                Ctrl->N.active = true;
                // 没有参数，直接跳过
                if(optarg==NULL)  break;
                {
                    ssize_t tmp = 0;
                    if(1 != sscanf(optarg, "%zd", &tmp)){
                        GRTBadOptionError(N, "");
                    }
                    if(tmp < 0){
                        GRTBadOptionError(N, "Can't set negative nmode(%zd).", tmp);
                    }
                    Ctrl->N.nmode = tmp;
                }
                
                Ctrl->N.nmode++;
                break;

            // -Ff1[/f2/df][+p]
            case 'F':
                Ctrl->F.active = true;
                {
                    char *string = strdup(optarg);
                    char *token = strtok(string, "+");
                    real_t a1, a2, df;
                    a1 = a2 = df = 0;
                    int nscan = sscanf(token, "%lf/%lf/%lf", &a1, &a2, &df);
                    if( !(nscan == 1 || nscan == 3)){
                        GRTBadOptionError(F, "");
                    };
                    if(nscan == 1 && a1 <= 0.0){
                        GRTBadOptionError(F, "Can't set a single nonpositive value.");
                    }
                    if(nscan == 1){
                        a2 = a1;
                        df = 1;
                    }
                    else if(nscan == 3){
                        if(df <= 0){
                            GRTBadOptionError(F, "Can't set nonpositive df(%lf).", df);
                        }
                        if(a1 < 0.0 || a2 <= 0.0){
                            GRTBadOptionError(F, "Can't set nonpositive f1(%lf), f2(%lf).", a1, a2);
                        }
                        if(a1 > a2){
                            GRTBadOptionError(F, "f1(%lf) > f2(%lf).", a1, a2);
                        }

                        // 跳过零频
                        a1 = GRT_MAX(a1, df);
                        a2 = GRT_MAX(a1, a2);
                    }
                    
                    bool isperiod = false;
                    // 处理 + 号指令
                    token = strtok(NULL, "+");
                    if(token != NULL){
                        switch (token[0]){
                            case 'p':
                                isperiod = true;
                                break;
                            default:
                                GRTBadOptionError(F, "+%s is not supported.", token);
                                break;
                        }
                    }

                    Ctrl->F.nf = floor((a2 - a1) / df + 1e-8) + 1;
                    Ctrl->F.freqs = GRT_SAFE_CALLOC(Ctrl->F.nf, sizeof(real_t));
                    for(size_t i = 0; i < Ctrl->F.nf; ++i){
                        if(isperiod){
                            Ctrl->F.freqs[Ctrl->F.nf-1 - i] = 1.0/(a1 + df*i);
                        } else {
                            Ctrl->F.freqs[i] = a1 + df*i;
                        }
                    }

                    GRT_SAFE_FREE_PTR(string);
                }
                break;
            
            // -X<freq>[+c<cmin>/<cmax>][+i<iref>]
            case 'X':
                Ctrl->X.active = true;
                {
                    char *string = strdup(optarg);
                    char *token = strtok(string, "+");
                    real_t fx = -1.0;
                    if(1 != sscanf(token, "%lf", &fx)){
                        GRTBadOptionError(X, "");
                    }
                    if(fx <= 0){
                        GRTBadOptionError(X, "Can't set nonpositive freq(%lf).", fx);
                    }

                    // 处理 + 号指令
                    while((token = strtok(NULL, "+")) != NULL){
                        switch (token[0]){
                            case 'c':
                                Ctrl->X.manual_crange = true;
                                if(2 != sscanf(token+1, "%lf/%lf", &Ctrl->X.cmin, &Ctrl->X.cmax)){
                                    GRTBadOptionError(X, "");
                                }
                                break;
                            case 'i':
                                Ctrl->X.manual_iref = true;
                                {
                                    ssize_t tmp = 0;
                                    if(1 != sscanf(token+1, "%zd", &tmp)){
                                        GRTBadOptionError(X, "");
                                    }
                                    if(tmp < 0){
                                        GRTBadOptionError(X, "Can't set negative iref(%zd).", tmp);
                                    }
                                    Ctrl->X.iref = tmp;
                                }
                                break;
                            default:
                                GRTBadOptionError(X, "+%s is not supported.", token);
                                break;
                        }
                    }

                    // 如果freqs已经在-F中申请了内存，则先释放
                    GRT_SAFE_FREE_PTR(Ctrl->F.freqs);
                    // 仅申请单一频率，用于输出久期函数
                    Ctrl->F.nf = 1;
                    Ctrl->F.freqs = GRT_SAFE_CALLOC(Ctrl->F.nf, sizeof(real_t));
                    Ctrl->F.freqs[0] = fx;

                    GRT_SAFE_FREE_PTR(string);
                }
                break;

            // -T+t<tol>+c<cgap>+r<thrd>+v<vgap>+u<dc>
            case 'T':
                Ctrl->T.active = true;
                {
                    char *line = strdup(optarg);
                    char *token = strtok(line, "+");
                    real_t p=0;
                    while(token != NULL){
                        switch(token[0]){
                            case 't':
                                if(1 != sscanf(token+1, "%lf", &p)){
                                    GRTBadOptionError(T+t, "");
                                }
                                Ctrl->T.satol = pow(10, -p);
                                if(!(Ctrl->T.satol > 0.0 && Ctrl->T.satol < 1.0)){
                                    GRTBadOptionError(T+t, "Adaptive tolerance must be between zero and one.");
                                }
                                break;
                            case 'c':
                                if(1 != sscanf(token+1, "%lf", &p)){
                                    GRTBadOptionError(T+k, "");
                                }
                                Ctrl->T.cgap = pow(10, -p);
                                break;
                            case 'r':
                                if(1 != sscanf(token+1, "%lf", &p)){
                                    GRTBadOptionError(T+r, "");
                                }
                                Ctrl->T.rtol = pow(10, -p);
                                break;
                            case 'v':
                                if(1 != sscanf(token+1, "%lf", &p)){
                                    GRTBadOptionError(T+v, "");
                                }
                                Ctrl->T.vgap = pow(10, -p);
                                break;
                            case 'u':
                                if(1 != sscanf(token+1, "%lf", &p)){
                                    GRTBadOptionError(T+v, "");
                                }
                                Ctrl->T.uniform_dc = pow(10, -p);
                                break;
                            default:
                                GRTBadOptionError(T, "-T+%s is not supported.", token);
                                break;
                        }
                        token = strtok(NULL, "+");
                    } // END -T loop

                    GRT_SAFE_FREE_PTR(line);
                }
                break;

            // 多线程数 -Pnthreads
            case 'P':
                Ctrl->P.active = true;
                if(1 != sscanf(optarg, "%d", &Ctrl->P.nthreads)){
                    GRTBadOptionError(P, "");
                };
                if(Ctrl->P.nthreads <= 0){
                    GRTBadOptionError(P, "Nonpositive value in -P is not supported.");
                }
                grt_set_num_threads(Ctrl->P.nthreads);
                break;

            // -G
            case 'G':
                Ctrl->G.active = true;
                break;

            // -I
            case 'I':
                Ctrl->Iref.active = true;
                break;

            // 静默输出
            case 's':
                Ctrl->s.active = true;
                break;

            GRT_Common_Options_in_Switch((char)(optopt));
        }
    }

    // 检查必须设置的参数是否有设置
    GRTCheckOptionSet(argc > 1);
    GRTCheckOptionActive(Ctrl, M);
    GRTCheckOptionActive(Ctrl, S);
    if( ! Ctrl->X.active){
        GRTCheckOptionActive(Ctrl, C);
    }
    if(Ctrl->F.active + Ctrl->X.active != 1){
        GRTRaiseError("Need set and only set one of -F and -X. Use '-h' for help.\n");
    }

    // 设置 -X 时单独输出函数值
    if(Ctrl->X.active){
        Ctrl->s.active = false;
    }

    // 默认只找基阶
    // 如果注释这句，则根据找零点函数中的限制，
    // 会寻找当前频段内所有根
    if(! Ctrl->N.active){
        Ctrl->N.nmode = 1;
    }

}


/** 子模块主函数 */
int eigenv_main(int argc, char **argv){
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));

    // 传入参数 
    getopt_from_command(Ctrl, argc, argv);

    // 读入模型
    Ctrl->M.mod1d = grt_read_mod1d_from_file(Ctrl->M.s_modelpath, -1.0, -1.0, true, !Ctrl->X.active);
    MODEL1D *mod1d = Ctrl->M.mod1d;
    // 频散模型没有震源和台站，不调用依赖虚拟层索引的边界设置函数
    mod1d->topbound = Ctrl->B.topbound;
    mod1d->botbound = Ctrl->B.botbound;
    if(Ctrl->B.active){
        for(size_t i = 0; i < mod1d->n; ++i){
            if(mod1d->isLiquid[i]){
                GRTBadOptionError(B, "Boundary options require an all-solid model.");
            }
        }
    }
    if(Ctrl->V.active && Ctrl->X.manual_crange){
        GRTBadOptionError(V, "Cannot combine -V with -X+c.");
    }

    // 命令行和 C 接口共用参数初始化、搜索范围及搜根流程
    EIGENV_INFO *eigmet = grt_init_eigenv_info(Ctrl->F.nf, Ctrl->F.freqs, Ctrl->S.wtype, Ctrl->N.nmode);
    eigmet->use_opt = !Ctrl->G.active;
    eigmet->build_iref = Ctrl->Iref.active;
    eigmet->print_sec = Ctrl->X.active;
    eigmet->satol = Ctrl->T.satol;
    eigmet->uniform_dc = Ctrl->T.uniform_dc;
    eigmet->cgap = Ctrl->T.cgap;
    eigmet->rtol = Ctrl->T.rtol;
    eigmet->vgap = Ctrl->T.vgap;
    eigmet->manual_crange = Ctrl->V.active || Ctrl->X.manual_crange;
    eigmet->cmin = Ctrl->V.active ? Ctrl->V.cmin : Ctrl->X.cmin;
    eigmet->cmax = Ctrl->V.active ? Ctrl->V.cmax : Ctrl->X.cmax;
    eigmet->manual_iref = Ctrl->X.manual_iref;
    eigmet->iref = Ctrl->X.iref;
    grt_compute_eigenv(mod1d, eigmet, !Ctrl->s.active);

    if(Ctrl->X.active){
        goto FINISH;
    }

    // 如有需要，可打印函数求值次数
    // if(! Ctrl->s.active) printf("# Number of evaluation: %zu\n", eigmet->neval);

    // 生成总命令
    char *full_command = NULL;
    GRT_SAFE_ASPRINTF(&full_command, GRT_MAIN_COMMAND);
    for(int i = 0; i < argc; ++i){
        char *tmp1=NULL;
        GRT_SAFE_ASPRINTF(&tmp1, "%s %s", full_command, argv[i]);
        GRT_SAFE_FREE_PTR(full_command);
        full_command = tmp1;
    }

    // 输出频散结果
    grt_output_cdisp(Ctrl->C.s_phasepath, full_command, mod1d, eigmet);
    GRT_SAFE_FREE_PTR(full_command);
    
FINISH:
    grt_free_eigenv_info(eigmet);

    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}



