/**
 * @file   grt_stress.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-03-28
 * 
 *    根据预先合成的位移空间导数，组合成应力张量（由于有衰减，须在频域内进行）
 * 
 */

#include "grt.h"

/** 该子模块的参数控制结构体 */
typedef struct {
    struct {
        bool active;
        char *path;  ///< 合成结果目录
    } G;
} GRT_MODULE_CTRL;


/** 释放结构体的内存 */
static void free_Ctrl(GRT_MODULE_CTRL *Ctrl){
    GRT_SAFE_FREE_PTR(Ctrl->G.path);
    GRT_SAFE_FREE_PTR(Ctrl);
}


/** 打印使用说明 */
static void print_help(){
printf("\n"
"[grt stress] %s\n\n", GRT_VERSION);printf(
"    Combine spatial derivatives of displacements into stress tensor.\n"
"    (unit: dyne/cm^2 = 0.1 Pa)\n"
"    Input must be a `syn` output computed with -e.\n"
"    Six SAC files are written to the same directory.\n"
"\n\n"
"Usage:\n"
"----------------------------------------------------------------\n"
"    grt stress -G<syn_dir> [-h]\n"
"\n"
"Options:\n"
"----------------------------------------------------------------\n"
"    -G<syn_dir>   Input receiver directory or root of multiple receiver\n"
"                  directories produced by `syn` with -e. Results are\n"
"                  written to each receiver directory.\n"
"\n"
"    -h            Display this help message.\n"
"\n\n"
);
}


/** 从命令行中读取选项，处理后记录到参数控制结构体 */
static void getopt_from_command(GRT_MODULE_CTRL *Ctrl, int argc, char **argv){
    // 仅为兼容旧命令保留模块名后的目录参数，帮助文档统一使用 -G
    bool legacy_path = argc > 1 && argv[1][0] != '-';
    if(legacy_path) {
        Ctrl->G.active = true;
        Ctrl->G.path = strdup(argv[1]);
        optind = 2;
    }

    int opt;
    while((opt = getopt(argc, argv, ":G:h")) != -1) {
        switch(opt) {
            case 'G':
                if(legacy_path) {
                    GRTRaiseError("Cannot combine -G with a positional directory. Use '-h' for help.");
                }
                Ctrl->G.active = true;
                GRT_SAFE_FREE_PTR(Ctrl->G.path);
                Ctrl->G.path = strdup(optarg);
                break;

            GRT_Common_Options_in_Switch((char)optopt);
        }
    }

    GRTCheckOptionActive(Ctrl, G);
    if(legacy_path) {
        GRTRaiseWarning("Passing the input directory as a positional argument is deprecated. Use \"grt %s -G<syn_dir>\" instead.", GRT_MODULE_NAME);
    }
}

/**
 * 由一个接收点的位移和空间导数计算动态应力张量
 * 在时域计算应变，在频域使用随频率变化的拉梅常数计算应力，再逆变换回时域
 *
 * @param[in]   npts     时间采样点数
 * @param[in]   dt       时间采样间隔 (s)
 * @param[in]   dist     震中距 (km)，仅 ZRT 使用
 * @param[in]   rot2ZNE  是否使用 ZNE 分量
 * @param[in]   u        位移 (cm)，下标依次为分量和采样点
 * @param[in]   upar     位移偏导，下标依次为求导方向、分量和采样点
 * @param[out]  res      动态应力分量 cd (dyne/cm^2) 存入 res[d][c]，其中 c <= d，每个分量长度为 npts
 * @param[in]   va       接收点 P 波速度 (km/s)
 * @param[in]   vb       接收点 S 波速度 (km/s)
 * @param[in]   rho      接收点密度 (g/cm^3)
 * @param[in]   Qainv    接收点 P 波品质因子的倒数
 * @param[in]   Qbinv    接收点 S 波品质因子的倒数
 */
static void compute_stress(
    size_t npts, real_t dt, real_t dist, bool rot2ZNE, real_t *const u[3], real_t *const upar[3][3], real_t *const res[3][3],
    real_t va, real_t vb, real_t rho, real_t Qainv, real_t Qbinv)
{
    size_t nf = npts / 2 + 1;
    real_t df = 1.0 / (npts * dt);
    FFTW_HOLDER *fwd = grt_create_fftw_holder_R2C_1D(npts, dt, nf, df);
    FFTW_HOLDER *inv = grt_create_fftw_holder_C2R_1D(npts, dt, nf, df);

    // 暂用结果数组保存六个应变分量，体应变直接写入正变换缓冲区
    for(size_t i = 0; i < npts; ++i) {
        fwd->w_t[i] = grt_strain(i, dist, rot2ZNE, u, upar, res);
    }
    fftw_execute(fwd->plan);

    // 预计算频域的剪切模量和各正应力分量共用的 lambda * tr(e)
    cplx_t *mus = GRT_SAFE_MALLOC(nf * sizeof(*mus));
    cplx_t *lam_ukk = GRT_SAFE_MALLOC(nf * sizeof(*lam_ukk));
    for(size_t i = 0; i < nf; ++i) {
        real_t freq = (i == 0) ? 0.01 : df * i;
        real_t w = PI2 * freq;
        cplx_t atta = grt_attenuation_law(Qainv, PI2 * (nf - 1) * df, w);
        cplx_t attb = grt_attenuation_law(Qbinv, PI2 * (nf - 1) * df, w);
        mus[i] = vb * vb * attb * attb * rho * 1e10;
        cplx_t lam = va * va * atta * atta * rho * 1e10 - 2.0 * mus[i];
        lam_ukk[i] = lam * fwd->W_f[i];
    }

    // 每个应变分量只做一次正变换，得到应力谱后逆变换回原数组
    for(int c = 0; c < GRT_CHANNEL_NUM; ++c) {
        for(int d = c; d < GRT_CHANNEL_NUM; ++d) {
            memcpy(fwd->w_t, res[d][c], sizeof(*fwd->w_t) * npts);
            fftw_execute(fwd->plan);
            for(size_t i = 0; i < nf; ++i) {
                inv->W_f[i] = 2.0 * mus[i] * fwd->W_f[i];
                if(c == d) {
                    inv->W_f[i] += lam_ukk[i];
                }
            }
            fftw_execute(inv->plan);
            for(size_t i = 0; i < npts; ++i) {
                res[d][c][i] = inv->w_t[i] / npts;
            }
        }
    }

    grt_destroy_fftw_holder(fwd);
    grt_destroy_fftw_holder(inv);
    GRT_SAFE_FREE_PTR(lam_ukk);
    GRT_SAFE_FREE_PTR(mus);
}


/** 子模块主函数 */
int stress_main(int argc, char **argv){
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));

    getopt_from_command(Ctrl, argc, argv);

    // ----------------------------------------------------------------------------------
    // 各接收目录独立读取、计算和保存
    size_t nr;
    char **dirs = grt_syn_output_receiver_directories(Ctrl->G.path, &nr);
    for(size_t ir = 0; ir < nr; ++ir) {
        // 开始读取计算，输出6个量
        char c1, c2;
        char *s_filepath = NULL;

        // 输出分量格式，即是否需要旋转到ZNE
        bool rot2ZNE = false;

        // 三分量
        const char *chs = NULL;

        // 判断标志性文件是否存在，来判断输出使用ZNE还是ZRT
        GRT_SAFE_ASPRINTF(&s_filepath, "%s/nN.sac", dirs[ir]);
        rot2ZNE = (access(s_filepath, F_OK) == 0);
        GRT_SAFE_FREE_PTR(s_filepath);

        // 指示特定的通道名
        chs = (rot2ZNE)? GRT_ZNE_CODES : GRT_ZRT_CODES;


        // 读取一个头段变量，获得基本参数，分配数组内存
        GRT_SAFE_ASPRINTF(&s_filepath, "%s/%c%c.sac", dirs[ir], tolower(chs[0]), chs[0]);

        SACTRACE *insac = grt_read_SACTRACE(s_filepath, true);
        GRT_SAFE_FREE_PTR(s_filepath);

        int npts = insac->hd.npts;
        real_t dt = insac->hd.delta;
        real_t dist = insac->hd.dist;
        real_t va = GRT_SACHEAD_GET_RCV_VP(&insac->hd);
        real_t vb = GRT_SACHEAD_GET_RCV_VS(&insac->hd);
        real_t rho = GRT_SACHEAD_GET_RCV_RHO(&insac->hd);
        real_t Qainv = GRT_SACHEAD_GET_RCV_QP_INV(&insac->hd);
        real_t Qbinv = GRT_SACHEAD_GET_RCV_QS_INV(&insac->hd);

        SACTRACE *outsac = grt_copy_SACTRACE(insac, true);
        grt_free_SACTRACE(insac);

        // 保存位移、九个空间导数及张量结果，数组下标依次表示求导方向和分量
        real_t *u[GRT_CHANNEL_NUM];
        real_t *upar[GRT_CHANNEL_NUM][GRT_CHANNEL_NUM];
        real_t *res[GRT_CHANNEL_NUM][GRT_CHANNEL_NUM];
        for(int c=0; c<GRT_CHANNEL_NUM; ++c){
            GRT_SAFE_ASPRINTF(&s_filepath, "%s/%c.sac", dirs[ir], chs[c]);
            insac = grt_read_SACTRACE(s_filepath, false);
            GRT_SAFE_FREE_PTR(s_filepath);
            u[c] = insac->data;
            insac->data = NULL;
            grt_free_SACTRACE(insac);
            for(int c2=0; c2<GRT_CHANNEL_NUM; ++c2){
                GRT_SAFE_ASPRINTF(&s_filepath, "%s/%c%c.sac", dirs[ir], tolower(chs[c2]), chs[c]);
                insac = grt_read_SACTRACE(s_filepath, false);
                GRT_SAFE_FREE_PTR(s_filepath);
                upar[c2][c] = insac->data;
                insac->data = NULL;
                grt_free_SACTRACE(insac);
                res[c2][c] = GRT_SAFE_CALLOC(npts, sizeof(*res[c2][c]));
            }
        }

        // 所有位移和导数读取完毕，计算当前接收点的张量
        compute_stress(npts, dt, dist, rot2ZNE, u, upar, res, va, vb, rho, Qainv, Qbinv);

        // 写出6个分量
        for(int i1=0; i1<3; ++i1){
            c1 = chs[i1];
            for(int i2=i1; i2<3; ++i2){
                c2 = chs[i2];
                memcpy(outsac->data, res[i2][i1], sizeof(*outsac->data)*npts);
                sprintf(outsac->hd.kcmpnm, "%c%c", c1, c2);
                GRT_SAFE_ASPRINTF(&s_filepath, "%s/stress_%c%c.sac", dirs[ir], c1, c2);
                grt_write_SACTRACE(s_filepath, outsac);
                GRT_SAFE_FREE_PTR(s_filepath);
            }
        }

        // 当前接收点的张量已保存，释放读取和计算时使用的数组
        for(int c=0; c<GRT_CHANNEL_NUM; ++c){
            GRT_SAFE_FREE_PTR(u[c]);
            for(int c2=0; c2<GRT_CHANNEL_NUM; ++c2){
                GRT_SAFE_FREE_PTR(upar[c2][c]);
                GRT_SAFE_FREE_PTR(res[c2][c]);
            }
        }
        grt_free_SACTRACE(outsac);
        GRT_SAFE_FREE_PTR(s_filepath);
    }

    // 释放所有接收目录路径
    for(size_t ir = 0; ir < nr; ++ir) {
        GRT_SAFE_FREE_PTR(dirs[ir]);
    }
    GRT_SAFE_FREE_PTR(dirs);

    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}
