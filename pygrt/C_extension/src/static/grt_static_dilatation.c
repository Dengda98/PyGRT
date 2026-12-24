/**
 * @file   grt_static_dilatation.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-24
 *
 *    根据静态位移空间导数计算体应变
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
 * @param[in,out]  Ctrl  模块控制结构体
 */
static void free_Ctrl(GRT_MODULE_CTRL *Ctrl)
{
    GRT_SAFE_FREE_PTR(Ctrl->G.path);
    GRT_SAFE_FREE_PTR(Ctrl);
}

/** 打印使用说明 */
static void print_help(void)
{
printf("\n"
"[grt static dilatation] %s\n\n", GRT_VERSION);printf(
"    Compute static dilatation (the divergence of the displacement field).\n"
"    The result is written back to the same NetCDF file as dilatation.\n"
"\n\n"
"Usage:\n"
"----------------------------------------------------------------\n"
"    grt static dilatation -G<ingrid> [-h]\n"
"\n"
"Options:\n"
"----------------------------------------------------------------\n"
"    -G<ingrid>    Input static synthesis NetCDF file computed with -e.\n"
"\n"
"    -h            Display this help message.\n"
"\n\n"
);
}

/**
 * 从命令行中读取选项
 *
 * @param[out]  Ctrl  模块控制结构体
 * @param[in]   argc  命令行参数数量
 * @param[in]   argv  命令行参数数组
 */
static void getopt_from_command(GRT_MODULE_CTRL *Ctrl, int argc, char **argv)
{
    int opt;
    while((opt = getopt(argc, argv, ":G:h")) != -1) {
        switch(opt) {

            // 静态合成 NetCDF 文件
            case 'G':
                Ctrl->G.active = true;
                GRT_SAFE_FREE_PTR(Ctrl->G.path);
                Ctrl->G.path = strdup(optarg);
                break;

            GRT_Common_Options_in_Switch((char)optopt);
        }
    }

    GRTCheckOptionActive(Ctrl, G);
}

/**
 * 按接收布局读取一个位移或偏导分量
 *
 * @param[in]  ncid  输入文件 ID
 * @param[in]  info  接收布局
 * @param[in]  name  变量名
 * @return           按接收点顺序展平的数据
 */
static real_t *read_component(int ncid, const RCV_NC_INFO *info, const char *name)
{
    int varid;
    NC_CHECK(nc_inq_varid(ncid, name, &varid));
    grt_nc_check_var_dimensions(ncid, varid, name, info->ndims, info->dimids);
    real_t *data = GRT_SAFE_MALLOC(info->npts * sizeof(*data));
    NC_CHECK(NC_FUNC_REAL(nc_get_var)(ncid, varid, data));
    return data;
}

/** 子模块主函数 */
int static_dilatation_main(int argc, char **argv)
{
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));
    getopt_from_command(Ctrl, argc, argv);

    // 确认文件中包含位移偏导，按合成时的坐标系读取分量
    int ncid, calc_upar, rot2ZNE;
    GRTCheckFileExist(Ctrl->G.path);
    NC_CHECK(nc_open(Ctrl->G.path, NC_WRITE, &ncid));
    NC_CHECK(nc_get_att_int(ncid, NC_GLOBAL, "calc_upar", &calc_upar));
    if(!calc_upar) {
        GRTRaiseError("Input file does not contain displacement derivatives. Use -e during synthesis.");
    }
    NC_CHECK(nc_get_att_int(ncid, NC_GLOBAL, "rot2ZNE", &rot2ZNE));

    RCV_NC_INFO info;
    grt_rcv_nc_info_load(ncid, &info);
    real_t *zZ = read_component(ncid, &info, "zZ");
    real_t *xX, *yY, *ur = NULL;
    if(rot2ZNE) {
        xX = read_component(ncid, &info, "nN");
        yY = read_component(ncid, &info, "eE");
    } else {
        grt_rcv_nc_info_load_coordinates(ncid, &info);
        xX = read_component(ncid, &info, "rR");
        yY = read_component(ncid, &info, "tT");
        ur = read_component(ncid, &info, "R");
    }

    // 复用 zZ 的内存存放结果，仅 ZRT 需要逐点计算震中距
    for(size_t i = 0; i < info.npts; ++i) {
        real_t dist = rot2ZNE ? 0.0 : hypot(info.norths[i], info.easts[i]);
        zZ[i] = grt_dilatation(zZ[i], xX[i], yY[i], rot2ZNE, ur ? ur[i] : 0.0, dist);
    }

    // 将结果写回原文件，保留原有的接收布局
    grt_static_nc_write_scalar(ncid, &info, "dilatation", zZ);
    NC_CHECK(nc_close(ncid));

    GRT_SAFE_FREE_PTR(zZ);
    GRT_SAFE_FREE_PTR(xX);
    GRT_SAFE_FREE_PTR(yY);
    GRT_SAFE_FREE_PTR(ur);
    grt_rcv_nc_info_free(&info);
    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}
