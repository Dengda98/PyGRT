/**
 * @file   grt_static_stress.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-04-08
 * 
 *    根据预先合成的静态位移空间导数，组合成静态应力张量
 * 
 */

#include "grt.h"

/** 该子模块的参数控制结构体 */
typedef struct {
    struct {
        bool active;
        char *path;  ///< 静态合成 NetCDF 文件
    } G;
} GRT_MODULE_CTRL;

/**
 * 释放模块控制结构体
 *
 * @param[in,out]  Ctrl   模块控制结构体
 */
static void free_Ctrl(GRT_MODULE_CTRL *Ctrl){
    GRT_SAFE_FREE_PTR(Ctrl->G.path);
    GRT_SAFE_FREE_PTR(Ctrl);
}

/** 打印使用说明 */
static void print_help(){
printf("\n"
"[grt static stress] %s\n\n", GRT_VERSION);printf(
"    Compute the static stress tensor from a static syn output file\n"
"    (unit: dyne/cm^2 = 0.1 Pa) and write the result back to the\n"
"    same nc file. The input must be generated with -e.\n"
"    Output variables are stress_ZZ, stress_ZR, stress_ZT, stress_RR,\n"
"    stress_RT, and stress_TT for ZRT, or stress_ZZ, stress_ZN,\n"
"    stress_ZE, stress_NN, stress_NE, and stress_EE for ZNE.\n"
"\n\n"
"Usage:\n"
"----------------------------------------------------------------\n"
"    grt static stress -G<ingrid> [-h]\n"
"\n"
"Options:\n"
"----------------------------------------------------------------\n"
"    -G<ingrid>    Input static synthesis NetCDF file computed with -e.\n"
"                  Results are written back to the same file.\n"
"\n"
"    -h            Display this help message.\n"
"\n"
"Examples:\n"
"----------------------------------------------------------------\n"
"    grt static syn -Gstgrn.nc -Su1e16 -e -Ostsyn.nc\n"
"    grt static stress -Gstsyn.nc\n"
"\n\n\n"
);
}


/**
 * 从命令行中读取选项
 *
 * @param[out]  Ctrl   模块控制结构体
 * @param[in]   argc   命令行参数数量
 * @param[in]   argv   命令行参数数组
 */
static void getopt_from_command(GRT_MODULE_CTRL *Ctrl, int argc, char **argv){
    // 仅为兼容旧命令保留模块名后的文件参数，帮助文档统一使用 -G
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
                    GRTRaiseError("Cannot combine -G with a positional file. Use '-h' for help.");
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
        GRTRaiseWarning("Passing the input file as a positional argument is deprecated. Use \"grt %s -G<ingrid>\" instead.", GRT_MODULE_NAME);
    }
}


/**
 * 由全局属性读取标量 rcv_va、rcv_vb、rcv_rho 并填充模量数组
 *
 * @param[in]   ncid   NetCDF 文件 ID
 * @param[in]   npts   接收点数量
 * @param[out]  mu     各接收点剪切模量
 * @param[out]  lam    各接收点第一拉梅常数
 */
static void fill_mu_lam_from_global_atts(int ncid, size_t npts, real_t *mu, real_t *lam)
{
    real_t rcv_va=0.0, rcv_vb=0.0, rcv_rho=0.0;
    NC_CHECK(NC_FUNC_REAL(nc_get_att) (ncid, NC_GLOBAL, "rcv_va", &rcv_va));
    NC_CHECK(NC_FUNC_REAL(nc_get_att) (ncid, NC_GLOBAL, "rcv_vb", &rcv_vb));
    NC_CHECK(NC_FUNC_REAL(nc_get_att) (ncid, NC_GLOBAL, "rcv_rho", &rcv_rho));
    real_t rcv_mu  = rcv_vb*rcv_vb*rcv_rho*1e10;
    real_t rcv_lam = rcv_va*rcv_va*rcv_rho*1e10 - 2.0*rcv_mu;
    for(size_t i = 0; i < npts; ++i){
        mu[i]  = rcv_mu;
        lam[i] = rcv_lam;
    }
}


/**
 * 由一个接收点的位移和空间导数计算静态应力张量
 *
 * @param[in]   i        接收点下标
 * @param[in]   dist     震中距 (km)，仅 ZRT 使用
 * @param[in]   rot2ZNE  是否使用 ZNE 分量
 * @param[in]   u        位移 (cm)，下标依次为分量和接收点
 * @param[in]   upar     位移偏导，下标依次为求导方向、分量和接收点
 * @param[out]  res      静态应力分量 cd (dyne/cm^2) 存入 res[d][c][i]，其中 c <= d
 * @param[in]   mu       剪切模量 (dyne/cm^2)
 * @param[in]   lam      第一拉梅常数 (dyne/cm^2)
 */
static void compute_stress(
    size_t i, real_t dist, bool rot2ZNE, real_t *const u[3], real_t *const upar[3][3], real_t *const res[3][3], real_t mu, real_t lam)
{
    // 先计算应变和体应变，再按各向同性本构关系将应变原位转换为应力
    real_t lam_ukk = lam * grt_strain(i, dist, rot2ZNE, u, upar, res);
    for(int c = 0; c < GRT_CHANNEL_NUM; ++c) {
        for(int d = c; d < GRT_CHANNEL_NUM; ++d) {
            res[d][c][i] *= 2.0 * mu;
        }
        res[c][c][i] += lam_ukk;
    }
}


/** 子模块主函数 */
int static_stress_main(int argc, char **argv){
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));

    getopt_from_command(Ctrl, argc, argv);

    // nc 文件相关变量
    int in_ncid;
    int in_syn_varids[GRT_CHANNEL_NUM];
    int in_syn_upar_varids[GRT_CHANNEL_NUM][GRT_CHANNEL_NUM];
    int out_varids[GRT_CHANNEL_NUM][GRT_CHANNEL_NUM];

    // 打开 nc 文件
    GRTCheckFileExist(Ctrl->G.path);
    NC_CHECK(nc_open(Ctrl->G.path, NC_WRITE, &in_ncid));

    // 输出分量格式，即是否需要旋转到ZNE
    bool rot2ZNE = false;

    // 读入数据是否旋转到ZNE
    {
        int rot2ZNE_int;
        NC_CHECK(nc_get_att_int(in_ncid, NC_GLOBAL, "rot2ZNE", &rot2ZNE_int));
        rot2ZNE = !(rot2ZNE_int == 0);
    }

    // 三分量
    const char *chs = (rot2ZNE)? GRT_ZNE_CODES : GRT_ZRT_CODES;

    // 读入的数据是否有位移偏导
    int calc_upar;
    NC_CHECK(nc_get_att_int(in_ncid, NC_GLOBAL, "calc_upar", &calc_upar));
    if(calc_upar == 0){
        GRTRaiseError("Input grid didn't have displacement derivatives.");
    }

    // 识别接收布局，并将坐标展平供统一计算
    RCV_NC_INFO rcv_info;
    grt_rcv_nc_info_load(in_ncid, &rcv_info);
    if(!rot2ZNE) {
        grt_rcv_nc_info_load_coordinates(in_ncid, &rcv_info);
    }
    size_t npts = rcv_info.npts;
    int out_ndims = rcv_info.ndims;
    int out_dimids[2] = {rcv_info.dimids[0], rcv_info.dimids[1]};

    // 逐点物性参数 mu/lam
    real_t *mu  = GRT_SAFE_CALLOC(npts, sizeof(real_t));
    real_t *lam = GRT_SAFE_CALLOC(npts, sizeof(real_t));
    if(rcv_info.layout != GRT_RCV_NC_LAYOUT_GRID){
        int va_varid;
        if(nc_inq_varid(in_ncid, "rcv_va", &va_varid) == NC_NOERR){
            int vb_varid, rho_varid;
            real_t *rcv_va  = GRT_SAFE_CALLOC(npts, sizeof(real_t));
            real_t *rcv_vb  = GRT_SAFE_CALLOC(npts, sizeof(real_t));
            real_t *rcv_rho = GRT_SAFE_CALLOC(npts, sizeof(real_t));
            NC_CHECK(NC_FUNC_REAL(nc_get_var) (in_ncid, va_varid, rcv_va));
            NC_CHECK(nc_inq_varid(in_ncid, "rcv_vb", &vb_varid));
            NC_CHECK(NC_FUNC_REAL(nc_get_var) (in_ncid, vb_varid, rcv_vb));
            NC_CHECK(nc_inq_varid(in_ncid, "rcv_rho", &rho_varid));
            NC_CHECK(NC_FUNC_REAL(nc_get_var) (in_ncid, rho_varid, rcv_rho));
            for(size_t i = 0; i < npts; ++i){
                mu[i]  = rcv_vb[i]*rcv_vb[i]*rcv_rho[i]*1e10;
                lam[i] = rcv_va[i]*rcv_va[i]*rcv_rho[i]*1e10 - 2.0*mu[i];
            }
            GRT_SAFE_FREE_PTR(rcv_va);
            GRT_SAFE_FREE_PTR(rcv_vb);
            GRT_SAFE_FREE_PTR(rcv_rho);
        } else {
            // 无逐点变量时回退到全局属性
            fill_mu_lam_from_global_atts(in_ncid, npts, mu, lam);
        }
    } else {
        fill_mu_lam_from_global_atts(in_ncid, npts, mu, lam);
    }

    // 读入合成位移偏导 varid
    for(int c=0; c<GRT_CHANNEL_NUM; ++c){
        char *s_title = NULL;
        GRT_SAFE_ASPRINTF(&s_title, "%c", toupper(chs[c]));
        NC_CHECK(nc_inq_varid(in_ncid, s_title, &in_syn_varids[c]));
        for(int c2=0; c2<GRT_CHANNEL_NUM; ++c2){
            GRT_SAFE_ASPRINTF(&s_title, "%c%c", tolower(chs[c2]), toupper(chs[c]));
            NC_CHECK(nc_inq_varid(in_ncid, s_title, &in_syn_upar_varids[c2][c]));
        }
        GRT_SAFE_FREE_PTR(s_title);
    }

    // 重新进入定义模式
    NC_CHECK(nc_redef(in_ncid));

    // 定义合成结果 varid
    for(int c=0; c<GRT_CHANNEL_NUM; ++c){
        char *s_title = NULL;
        for(int c2=c; c2<GRT_CHANNEL_NUM; ++c2){
            // 这里命名顺序要注意，例如 ZR -> mu*(u_{z,r} + u_{r,z})
            GRT_SAFE_ASPRINTF(&s_title, "stress_%c%c", toupper(chs[c]), toupper(chs[c2]));
            NC_CHECK(nc_def_var(in_ncid, s_title, NC_REAL, out_ndims, out_dimids, &out_varids[c2][c]));
        }
        GRT_SAFE_FREE_PTR(s_title);
    }

    // 结束定义模式
    NC_CHECK(nc_enddef(in_ncid));

    // 先读入内存
    real_t *u[GRT_CHANNEL_NUM];
    real_t *upar[GRT_CHANNEL_NUM][GRT_CHANNEL_NUM];
    // 计算结果
    real_t *res[GRT_CHANNEL_NUM][GRT_CHANNEL_NUM];
    for(int c=0; c<GRT_CHANNEL_NUM; ++c){
        u[c] = GRT_SAFE_CALLOC(npts, sizeof(real_t));
        NC_CHECK(NC_FUNC_REAL(nc_get_var) (in_ncid, in_syn_varids[c], u[c]));
        for(int c2=0; c2<GRT_CHANNEL_NUM; ++c2){
            res[c2][c] = GRT_SAFE_CALLOC(npts, sizeof(real_t));
            upar[c2][c] = GRT_SAFE_CALLOC(npts, sizeof(real_t));
            NC_CHECK(NC_FUNC_REAL(nc_get_var) (in_ncid, in_syn_upar_varids[c2][c], upar[c2][c]));
        }
    }

    for(size_t i = 0; i < npts; ++i) {
        real_t dist = rot2ZNE ? 0.0 : hypot(rcv_info.norths[i], rcv_info.easts[i]);
        compute_stress(i, dist, rot2ZNE, u, upar, res, mu[i], lam[i]);
    }

    // 写入 nc 文件
    for(int c=0; c<GRT_CHANNEL_NUM; ++c){
        for(int c2=c; c2<GRT_CHANNEL_NUM; ++c2){
            NC_CHECK(NC_FUNC_REAL(nc_put_var) (in_ncid, out_varids[c2][c], res[c2][c]));
        }
    }

    // 关闭文件
    NC_CHECK(nc_close(in_ncid));

    grt_rcv_nc_info_free(&rcv_info);
    GRT_SAFE_FREE_PTR(mu);
    GRT_SAFE_FREE_PTR(lam);
    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}
