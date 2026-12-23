/**
 * @file   grt_ker2asc.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-03-27
 * 
 * 将二进制核函数文件转为文本，输出到标准输出
 */

#include "grt.h"

/** 该子模块的参数控制结构体 */
typedef struct {
    /** 输入文件路径 */
    char *s_filepath;
} GRT_MODULE_CTRL;


/** 释放结构体的内存 */
static void free_Ctrl(GRT_MODULE_CTRL *Ctrl){
    GRT_SAFE_FREE_PTR(Ctrl->s_filepath);
    GRT_SAFE_FREE_PTR(Ctrl);
}

/** 打印使用说明 */
static void print_help(){
printf("\n"
"[grt ker2asc] %s\n\n", GRT_VERSION);printf(
"    Convert a binary kernel file to ASCII on standard output.\n"
"    The first column is wavenumber (K files) or phase velocity (C files).\n"
"\n\n"
"Usage:\n"
"----------------------------------------------------------------\n"
"    grt ker2asc <kernelfile>\n"
"\n\n\n"
);
}


/** 从命令行中读取选项，处理后记录到全局变量中 */
static void getopt_from_command(GRT_MODULE_CTRL *Ctrl, int argc, char **argv){
    (void)Ctrl;
    int opt;
    while ((opt = getopt(argc, argv, ":h")) != -1) {
        switch (opt) {
            GRT_Common_Options_in_Switch((char)(optopt));
        }
    }

    // 检查必选项有没有设置
    GRTCheckOptionSet(argc > 1);
}


/** 子模块主函数 */
int ker2asc_main(int argc, char **argv){
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));

    getopt_from_command(Ctrl, argc, argv);

    Ctrl->s_filepath = strdup(argv[1]);

    // 检查文件名是否存在
    GRTCheckFileExist(Ctrl->s_filepath);

    // 文件名首字母决定首列的采样坐标
    const char *basename = grt_get_basename(Ctrl->s_filepath);
    if(basename[0] != 'K' && basename[0] != 'C'){
        GRTRaiseError("Unsupported kernel file \"%s\". Expected a filename starting with K or C.", Ctrl->s_filepath);
    }
    const char *col0_name = (basename[0] == 'K') ? "k" : "c";
    FILE *fp = GRTCheckOpenFile(Ctrl->s_filepath, "rb");

    grt_extract_stats(NULL, stdout, col0_name);
    fputc('\n', stdout);
    while(grt_extract_stats(fp, stdout, col0_name) == 0){
        fputc('\n', stdout);
    }

    // 未知错误导致文件提前结束
    if (ferror(fp)) {
        GRTRaiseError("An unknown error caused the premature termination "
                      "of reading the file \"%s\".\n", Ctrl->s_filepath);
    }
    fclose(fp);

    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}
