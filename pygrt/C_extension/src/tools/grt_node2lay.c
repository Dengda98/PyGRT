/**
 * @file   grt_node2lay.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2026-12-28
 *
 *    将按深度给出的节点模型剖分为均匀层
 */

#include "grt.h"
#include "grt/common/ref_models.h"

/** 该子模块的参数控制结构体 */
typedef struct {
    struct {
        bool active;
        char *path;                                 ///< 节点模型文件或全球 1D 参考模型名称
        size_t count;                               ///< 节点数
        int ncols;                                  ///< 数据列数
        const real_t (*nodes)[GRT_MODARR_NCOL];     ///< 输入节点表
        real_t (*owned_nodes)[GRT_MODARR_NCOL];     ///< 外部节点表或展平时使用的参考模型副本
    } N;
    struct {
        bool active;
        real_t thickness;    ///< 最大子层厚度 (km)
    } H;
    struct {
        bool active;
        real_t depth;        ///< 最大剖分深度 (km)
    } D;
    struct {
        bool active;         ///< 剖分前展平球状节点式模型
        real_t radius;       ///< 球体半径 (km)
    } R;
} GRT_MODULE_CTRL;


/** 释放参数控制结构体 */
static void free_Ctrl(GRT_MODULE_CTRL *Ctrl)
{
    GRT_SAFE_FREE_PTR(Ctrl->N.path);
    GRT_SAFE_FREE_PTR(Ctrl->N.owned_nodes);
    GRT_SAFE_FREE_PTR(Ctrl);
}


/** 打印使用说明 */
static void print_help()
{
printf("\n"
"[grt node2lay] %s\n\n", GRT_VERSION);printf(
"    Convert properties sampled at depth nodes to homogeneous layers.\n"
"    By default, subdivide the original depth intervals without\n"
"    assuming a flat or spherical geometry.\n"
"\n"
"    Standard output starts with a # header listing names and units.\n"
"    The first column gives the depth (km) to the top of each layer.\n"
"    The last row starts the half-space.\n"
"\n\n"
"Usage:\n"
"----------------------------------------------------------------\n"
"    grt node2lay -N<nodes> -H<thickness> [-D<depth>] [-R<radius>] [-h]\n"
"\n\n"
"Options:\n"
"----------------------------------------------------------------\n"
"    -N<nodes>    Node file path or global 1D reference model name\n"
"                 (prem, ak135, ak135f, iasp91).\n"
"\n"
"         +-----------+----------+----------+-------------+----+----+\n"
"         | Depth(km) | Vp(km/s) | Vs(km/s) | Rho(g/cm^3) | Qp | Qs |\n"
"         +-----------+----------+----------+-------------+----+----+\n"
"\n"
"         Each input row gives properties at a node depth, while\n"
"         each output row gives constant properties for a whole layer.\n"
"\n"
"         List nodes from 0 km downward. At a discontinuity, give\n"
"         two rows at the same depth, upper side first.\n"
"         This is required at fluid-solid interfaces.\n"
"         Qp and Qs may be omitted together. Qs may be zero only\n"
"         in fluid layers (Vs = 0).\n"
"\n"
"    -H<thickness>\n"
"                 Maximum layer thickness (km). This limit sets the\n"
"                 number of equal layers between adjacent nodes.\n"
"                 Layer thickness may vary between intervals.\n"
"                 Interpolate properties linearly at each layer midpoint.\n"
"\n"
"    -D<depth>    Maximum depth in the original input model (km).\n"
"\n"
"    -R<radius>   Treat the input as a spherical node model of radius\n"
"                 R (km). The last input node depth must not exceed R.\n"
"\n"
"                 Flatten the nodes, then use -H to subdivide the\n"
"                 flattened depth intervals.\n"
"                 At original depth d, let eta = (R - d) / R.\n"
"                     d_flat   = -R * ln(eta)\n"
"                     Vp_flat  =  Vp / eta\n"
"                     Vs_flat  =  Vs / eta\n"
"                     rho_flat =  rho * eta^4\n"
"                 Qp and Qs are unchanged.\n"
"\n"
"    -h           Display this help message.\n"
"\n\n"
"Examples:\n"
"----------------------------------------------------------------\n"
"    grt node2lay -Ncrust.nodes -H5\n"
"    grt node2lay -Nprem -H5 -D800 > prem.mod\n"
"    grt node2lay -Niasp91 -R6371 -H25 -D800 > flat.mod\n"
"\n\n\n"
);
}


/** 读入节点，保留深度相同的上下侧记录，所有节点统一使用四列或六列 */
static real_t (*read_nodes(const GRT_MODULE_CTRL *Ctrl, size_t *count, int *ncols))[GRT_MODARR_NCOL]
{
    GRTCheckFileExist(Ctrl->N.path);
    FILE *fp = GRTCheckOpenFile(Ctrl->N.path, "r");
    real_t (*nodes)[GRT_MODARR_NCOL] = NULL;
    char *line = NULL;
    size_t len = 0, iline = 0, n = 0;
    while(grt_getline(&line, &len, fp) != -1){
        const char *cursor = line;
        ++iline;
        if(grt_is_comment_or_empty_line(cursor)){
            continue;
        }

        // 跳过文本标题和界面名称，首列为数值时严格检查整行
        real_t row[GRT_MODARR_NCOL] = {0};
        int j = 0;
        while(!grt_is_comment_or_empty_line(cursor)){
            char *end;
            real_t value = strtod(cursor, &end);
            if(j == 0 && end == cursor){
                break;
            }
            if(j == GRT_MODARR_NCOL || end == cursor || !isfinite(value) ||
               (*end && !isspace((unsigned char)*end) && *end != GRT_COMMENT_HEAD)){
                GRTRaiseError("Invalid node data on line %zu.", iline);
            }
            row[j++] = value;
            cursor = end;
        }
        if(j == 0){
            continue;
        }
        if((j != 4 && j != 6) || (n > 0 && j != *ncols)){
            GRTRaiseError("Expected four or six columns throughout the node file (line %zu).", iline);
        }
        *ncols = j;
        if(n == 0 && row[0] != 0.0){
            GRTRaiseError("The first node must be at zero depth (line %zu).", iline);
        }
        if(n > 0 && row[0] < nodes[n-1][0]){
            GRTRaiseError("Node depth decreases on line %zu.", iline);
        }
        if(n > 1 && row[0] == nodes[n-2][0]){
            GRTRaiseError("At most two nodes may share a depth (line %zu).", iline);
        }
        if(row[1] <= 0.0 || row[2] < 0.0 || row[3] <= 0.0){
            GRTRaiseError("Require positive Vp and density, and nonnegative Vs (line %zu).", iline);
        }
        if(j == 6 && !grt_valid_model_q(row[2], row[4], row[5])){
            GRTRaiseError("Require positive Qp and Qs, except that Qs may be zero for Vs = 0 (line %zu).", iline);
        }
        if(n > 0 && row[0] > nodes[n-1][0] && (row[2] == 0.0) != (nodes[n-1][2] == 0.0)){
            GRTRaiseError("Use a repeated depth at a fluid-solid interface (line %zu).", iline);
        }
        nodes = GRT_SAFE_REALLOC(nodes, (n+1)*sizeof(*nodes));
        memcpy(nodes[n], row, sizeof(row));
        ++n;
    }
    if(ferror(fp) || n == 0){
        GRTRaiseError("Cannot read nodes from %s.", Ctrl->N.path);
    }
    fclose(fp);
    GRT_SAFE_FREE_PTR(line);
    *count = n;
    return nodes;
}


/** 从命令行读取选项 */
static void getopt_from_command(GRT_MODULE_CTRL *Ctrl, int argc, char **argv)
{
    int opt;
    char extra;
    while((opt = getopt(argc, argv, ":N:H:D:R:h")) != -1){
        switch(opt){
            // -N<nodes>
            case 'N':
                Ctrl->N.active = true;
                GRT_SAFE_FREE_PTR(Ctrl->N.path);
                Ctrl->N.path = strdup(optarg);
                break;

            // -H<thickness>
            case 'H':
                Ctrl->H.active = true;
                if(sscanf(optarg, "%lf%c", &Ctrl->H.thickness, &extra) != 1 || Ctrl->H.thickness <= 0.0 || !isfinite(Ctrl->H.thickness)){
                    GRTBadOptionError(H, "Maximum layer thickness must be positive.");
                }
                break;

            // -D<depth>
            case 'D':
                Ctrl->D.active = true;
                if(sscanf(optarg, "%lf%c", &Ctrl->D.depth, &extra) != 1 || Ctrl->D.depth <= 0.0 || !isfinite(Ctrl->D.depth)){
                    GRTBadOptionError(D, "Maximum depth must be positive.");
                }
                break;

            // -R<radius>
            case 'R':
                Ctrl->R.active = true;
                if(sscanf(optarg, "%lf%c", &Ctrl->R.radius, &extra) != 1 || Ctrl->R.radius <= 0.0 || !isfinite(Ctrl->R.radius)){
                    GRTBadOptionError(R, "Sphere radius must be positive.");
                }
                break;

            GRT_Common_Options_in_Switch(optopt);
        }
    }

    GRTCheckOptionActive(Ctrl, N);
    GRTCheckOptionActive(Ctrl, H);
    if(optind < argc){
        GRTRaiseError("Unexpected argument '%s'.", argv[optind]);
    }

    if(strcasecmp(Ctrl->N.path, "prem") == 0){
        Ctrl->N.nodes = prem_nodes;
        Ctrl->N.count = sizeof(prem_nodes) / sizeof(prem_nodes[0]);
        Ctrl->N.ncols = 6;
    } else if(strcasecmp(Ctrl->N.path, "ak135") == 0){
        Ctrl->N.nodes = ak135_nodes;
        Ctrl->N.count = sizeof(ak135_nodes) / sizeof(ak135_nodes[0]);
        Ctrl->N.ncols = 4;
    } else if(strcasecmp(Ctrl->N.path, "ak135f") == 0){
        Ctrl->N.nodes = ak135f_nodes;
        Ctrl->N.count = sizeof(ak135f_nodes) / sizeof(ak135f_nodes[0]);
        Ctrl->N.ncols = 6;
    } else if(strcasecmp(Ctrl->N.path, "iasp91") == 0){
        Ctrl->N.nodes = iasp91_nodes;
        Ctrl->N.count = sizeof(iasp91_nodes) / sizeof(iasp91_nodes[0]);
        Ctrl->N.ncols = 4;
    } else {
        Ctrl->N.owned_nodes = read_nodes(Ctrl, &Ctrl->N.count, &Ctrl->N.ncols);
        Ctrl->N.nodes = Ctrl->N.owned_nodes;
    }

    // 用原始末节点深度校验半径，与 -D 无关
    real_t bottom = Ctrl->N.nodes[Ctrl->N.count-1][0];
    if(Ctrl->R.active && bottom > Ctrl->R.radius){
        GRTBadOptionError(R, "Last node depth (%.16g km) exceeds the sphere radius (%.16g km).", bottom, Ctrl->R.radius);
    }
}


/** 在球状节点式模型中截取所需的深度范围，再将各节点展平，返回保留的节点数 */
static size_t flatten_nodes(real_t nodes[][GRT_MODARR_NCOL], size_t n, int ncols, real_t depth, real_t radius)
{
    // 保留截止深度处的双节点，若截在两节点之间，先插值得到新的末节点
    while(n > 1 && nodes[n-1][0] > depth){
        --n;
    }
    if(nodes[n-1][0] < depth){
        const real_t *top = nodes[n-1];
        real_t *bot = nodes[n];
        real_t fraction = (depth - top[0]) / (bot[0] - top[0]);
        bot[0] = depth;
        for(int j = 1; j < ncols; ++j){
            bot[j] = top[j] + fraction * (bot[j] - top[j]);
        }
        ++n;
    }

    // 球心无法展平，跳过球心节点，以上一深度的节点作为半空间顶面
    while(n > 1 && nodes[n-1][0] == radius){
        --n;
    }

    // 按 EEFT 的物性变换逐节点展平，eta = r/R，Qp 和 Qs 不变
    for(size_t i = 0; i < n; ++i){
        real_t *row = nodes[i];
        real_t eta = (radius - row[0]) / radius;
        row[0] = -radius * log1p(-row[0] / radius);
        row[1] /= eta;
        row[2] /= eta;
        row[3] *= eta * eta * eta * eta;
        if(!isfinite(row[0]) || !isfinite(row[1]) || !isfinite(row[2]) || !isfinite(row[3]) || row[3] <= 0.0){
            GRTBadOptionError(R, "Flattened properties out of range at node %zu.", i+1);
        }
    }
    return n;
}


// 表头和数值共用各列的宽度
static const int column_width[] = {12, 10, 10, 11, 8, 8};


/** 输出各列名称和单位，品质因子无量纲 */
static void print_header(int ncols)
{
    static const char *const label[] = {"Depth(km)", "Vp(km/s)", "Vs(km/s)", "Rho(g/cm^3)", "Qp", "Qs"};
    printf("%c %*s", GRT_COMMENT_HEAD, column_width[0] - 2, label[0]);
    for(int j = 1; j < ncols; ++j){
        printf("  %*s", column_width[j], label[j]);
    }
    putchar('\n');
}


/** 输出层顶深度，按区间内的相对位置插值计算介质参数 */
static void print_layer(int ncols, real_t depth, const real_t *top, const real_t *bot, real_t fraction)
{
    printf("%*.4f", column_width[0], round(depth * 10000.0) / 10000.0);
    for(int j = 1; j < ncols; ++j){
        real_t value = top[j] + fraction*(bot[j] - top[j]);
        // 避免展平后的极小密度被舍入为零
        if(value > 0.0 && (value < 1e-2 || value >= 1e5)){
            printf("  %*.2e", column_width[j], value);
        } else {
            printf("  %*.*f", column_width[j], (j < 4) ? 4 : 2, value);
        }
    }
    putchar('\n');
}


/** 子模块主函数 */
int node2lay_main(int argc, char **argv)
{
    GRT_MODULE_CTRL *Ctrl = GRT_SAFE_CALLOC(1, sizeof(*Ctrl));
    getopt_from_command(Ctrl, argc, argv);

    size_t n = Ctrl->N.count;
    int ncols = Ctrl->N.ncols;
    const real_t (*nodes)[GRT_MODARR_NCOL] = Ctrl->N.nodes;
    real_t depth = nodes[n-1][0];
    if(Ctrl->D.active){
        depth = fmin(depth, Ctrl->D.depth);
    }
    if(Ctrl->R.active){
        // 外部节点表可原地展平，内置节点表只读，需先复制
        if(!Ctrl->N.owned_nodes){
            Ctrl->N.owned_nodes = GRT_SAFE_MALLOC(n * sizeof(*Ctrl->N.owned_nodes));
            memcpy(Ctrl->N.owned_nodes, nodes, n * sizeof(*Ctrl->N.owned_nodes));
            nodes = Ctrl->N.owned_nodes;
        }
        n = flatten_nodes(Ctrl->N.owned_nodes, n, ncols, depth, Ctrl->R.radius);
        depth = nodes[n-1][0];
    }
    if(depth + Ctrl->H.thickness == depth){
        GRTBadOptionError(H, "Layer thickness is too small to resolve at the requested depth.");
    }

    print_header(ncols);
    size_t i = 0;
    for(; i+1 < n && nodes[i][0] < depth; ++i){
        const real_t *top = nodes[i];
        const real_t *bot = nodes[i+1];
        if(top[0] == bot[0]){
            continue;
        }

        // 截断只缩短剖分范围，插值仍使用原始两节点间的深度差
        real_t span = bot[0] - top[0];
        real_t bottom = fmin(bot[0], depth);
        real_t height = bottom - top[0];
        // 余厚不超过最大层厚的 1e-4 倍时，不再增加一层
        size_t count = (size_t)fmax(1.0, ceil(height / Ctrl->H.thickness - 1e-4));
        real_t h = height/count;
        for(size_t j = 0; j < count; ++j){
            print_layer(ncols, top[0] + j*h, top, bot, (j+0.5)*h/span);
        }
        if(bot[0] > depth){
            print_layer(ncols, depth, top, bot, height/span);
            break;
        }
    }

    // 截止深度恰好落在间断面时，半空间使用下侧节点
    if(nodes[i][0] == depth){
        if(i+1 < n && nodes[i+1][0] == depth){
            ++i;
        }
        print_layer(ncols, depth, nodes[i], nodes[i], 0.0);
    }
    if(fflush(stdout) != 0 || ferror(stdout)){
        GRTRaiseError("Failed to write the layered model to standard output.");
    }
    free_Ctrl(Ctrl);
    return EXIT_SUCCESS;
}
