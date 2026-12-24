/**
 * @file   grt_dilatation.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-24
 *
 *    根据动态位移空间导数计算体应变
 */

#include "grt.h"

/** 该子模块的参数控制结构体 */
typedef struct {
    struct {
        bool active;
        char *path;  ///< 动态合成目录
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
"[grt dilatation] %s\n\n", GRT_VERSION);printf(
"    Compute dynamic dilatation (the divergence of the displacement field).\n"
"    The result is written to each receiver directory as dilatation.sac.\n"
"\n\n"
"Usage:\n"
"----------------------------------------------------------------\n"
"    grt dilatation -G<syn_dir> [-h]\n"
"\n"
"Options:\n"
"----------------------------------------------------------------\n"
"    -G<syn_dir>   Input receiver directory or root of multiple receiver\n"
"                  directories produced by `syn` or `lamb` with -e.\n"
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

            // 动态合成目录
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
 * 读取一个位移或偏导分量，检查时间采样是否一致
 *
 * @param[in]  dir   接收目录
 * @param[in]  name  分量名
 * @param[in]  ref   参考波形，读取首个分量时为 NULL
 * @return           当前分量的 SAC 波形
 */
static SACTRACE *read_component(const char *dir, const char *name, const SACTRACE *ref)
{
    char *path = NULL;
    GRT_SAFE_ASPRINTF(&path, "%s/%s.sac", dir, name);
    SACTRACE *sac = grt_read_SACTRACE(path, false);
    if(sac->hd.npts <= 0 || sac->hd.delta <= 0 ||
       (ref && (sac->hd.npts != ref->hd.npts || sac->hd.delta != ref->hd.delta || sac->hd.b != ref->hd.b))) {
        GRTRaiseError("Invalid or inconsistent time sampling in %s.", path);
    }
    GRT_SAFE_FREE_PTR(path);
    return sac;
}

/** 子模块主函数 */
int dilatation_main(int argc, char **argv)
{
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));
    getopt_from_command(Ctrl, argc, argv);

    size_t nr;
    char **dirs = grt_syn_output_receiver_directories(Ctrl->G.path, &nr);
    for(size_t ir = 0; ir < nr; ++ir) {
        // 与 strain 一样，根据 nN.sac 判断当前接收点的坐标系
        char *path = NULL;
        GRT_SAFE_ASPRINTF(&path, "%s/nN.sac", dirs[ir]);
        bool rot2ZNE = (access(path, F_OK) == 0);

        // 仅读取对角偏导，ZRT 还需径向位移
        SACTRACE *zZ = read_component(dirs[ir], "zZ", NULL);
        SACTRACE *xX, *yY, *ur = NULL;
        if(rot2ZNE) {
            xX = read_component(dirs[ir], "nN", zZ);
            yY = read_component(dirs[ir], "eE", zZ);
        } else {
            xX = read_component(dirs[ir], "rR", zZ);
            yY = read_component(dirs[ir], "tT", zZ);
            ur = read_component(dirs[ir], "R", zZ);
        }

        // 复用 zZ 的波形和头段，SAC 分量名最多 8 个字符
        for(int i = 0; i < zZ->hd.npts; ++i) {
            zZ->data[i] = grt_dilatation(zZ->data[i], xX->data[i], yY->data[i], rot2ZNE, ur ? ur->data[i] : 0.0, zZ->hd.dist);
        }
        snprintf(zZ->hd.kcmpnm, sizeof(zZ->hd.kcmpnm), "dilat");
        GRT_SAFE_ASPRINTF(&path, "%s/dilatation.sac", dirs[ir]);
        grt_write_SACTRACE(path, zZ);

        grt_free_SACTRACE(zZ);
        grt_free_SACTRACE(xX);
        grt_free_SACTRACE(yY);
        grt_free_SACTRACE(ur);
        GRT_SAFE_FREE_PTR(path);
        GRT_SAFE_FREE_PTR(dirs[ir]);
    }
    GRT_SAFE_FREE_PTR(dirs);
    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}
