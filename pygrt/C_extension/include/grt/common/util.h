/**
 * @file   util.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-08
 * 
 * 其它辅助函数
 * 
 */

#pragma once 

#include <stdio.h>
#include <stdbool.h>
#include <stdint.h>

#include "grt/common/const.h"
#include "grt/common/model.h"

/**
 * 指定分隔符，从一串字符串中分割出子字符串数组
 * 
 * @param[in]     string     原字符串
 * @param[in]     delim      分隔符
 * @param[out]    size       分割后的子字符串数组长度
 * 
 * @return   子字符串数组
 */
char ** grt_string_split(const char *string, const char *delim, size_t *size);

/**
 * 从文本文件中，将每行内容读入字符串数组
 * 
 * @param[in,out]     fp       文件指针
 * @param[out]        size     读入的字符串数组长度
 * 
 * @return   字符串数组
 * 
 */
char ** grt_string_from_file(FILE *fp, size_t *size);

/**
 * 从逗号列表、等间距范围或文本文件中读取非负且严格升序的数值数组
 *
 * @param[in]    optarg       数值列表、范围或文件路径
 * @param[out]   size         数值数组长度
 * @param[out]   s_values     原始字符串数组，可为 NULL；非 NULL 时由调用方释放
 * @param[in]    optname      用于报错的选项字符
 *
 * @return   新分配的数值数组，调用方释放
 */
real_t *grt_parse_real_array(const char *optarg, size_t *size, char ***s_values, char optname);

/**
 * 判断字符串是否由特定的若个字符组成（充分条件）
 * 
 * @param[in]    str      待检查的字符串
 * @param[in]    alws     允许的字符集合
 * 
 * @return  是否符合
 */
bool grt_string_composed_of(const char *str, const char *alws);

/**
 * 指定分隔符，获得字符串的分割出的子字符串数。
 * 相当于是 grt_string_split 函数的简化版本
 * 
 * @param[in]     string     原字符串
 * @param[in]     delim      分隔符
 * 
 * @return   子字符串数
 */
int grt_string_ncols(const char *string, const char* delim);

/**
 * 从路径字符串中找到用/或\\分隔的最后一项
 * 
 * @param[in]    path     路径字符串指针
 * 
 * @return   指向最后一项字符串的指针
 */
const char* grt_get_basename(const char* path);

/**
 * 检查动态格林函数输出根目录中的文件和目录
 *
 * @param[in]    output_dir    输出根目录
 * @param[in]    modelname     当前模型文件名
 */
void grt_check_greenfn_output_dir(const char *output_dir, const char *modelname);


/**
 * 去除字符串首尾空白
 * 
 * @param[in,out]     str    字符串
 */
void grt_trim_whitespace(char* str);


/**
 * 检查是否为空行
 *
 * @param[in]     line    读入一行的字符串
 */
bool grt_is_empty_line(const char* line);


/**
 * 检查是否为注释行
 *
 * @param[in]     line    读入一行的字符串
 */
bool grt_is_comment_line(const char* line);


/**
 * 检查是否为注释行或空行
 * 
 * @param[in]     line    读入一行的字符串
 */
bool grt_is_comment_or_empty_line(const char* line);


/**
 * 判断两个路径是否指向同一文件，路径字符串相同时也返回 true
 * Windows 下展开相对路径并忽略大小写，其他平台按设备号和 inode 比较
 *
 * @param[in]    path1   第一个文件路径
 * @param[in]    path2   第二个文件路径
 * @return       是否为同一文件
 */
bool grt_is_same_file(const char *path1, const char *path2);


/**
 * 将源文件复制到目标路径（覆盖已存在文件）
 *
 * @param[in]    src     源文件路径
 * @param[in]    dst     目标文件路径
 */
void grt_copy_file(const char *src, const char *dst);

/** 子进程标识，POSIX 下为进程号，Windows 下为进程句柄 */
typedef intptr_t GRT_PROCESS;

/**
 * 通过系统 shell 启动完整命令并立即返回，输出直接显示在终端
 * 命令遵循对应 shell 的语法，调用方负责检查拼入命令的路径等参数
 *
 * @param[in]    command    完整命令字符串，返回后即可释放
 * @return       子进程标识，必须通过 grt_wait_processes 等待结束
 */
GRT_PROCESS grt_start_command(const char *command);

/**
 * 等待一批子进程，全部回收后检查是否有失败的命令并报错
 *
 * @param[in]    count      进程数
 * @param[in]    processes  子进程标识数组，每个进程只能等待一次
 */
void grt_wait_processes(size_t count, const GRT_PROCESS *processes);

/**
 * 通过系统 shell 执行完整命令并等待结束，命令失败时直接报错
 *
 * @param[in]    command    完整命令字符串
 */
void grt_run_command(const char *command);

/**
 * 由于 Windows MSYS2 环境没有 getline 函数（即使定义了 _GNU_SOURCE）
 * 所以这里需要使用自定义的 getline 函数，参数与 POSIX 定义相同
 */
ssize_t grt_getline(char **lineptr, size_t *n, FILE *stream);

/**
 * 计算复数指数与 1 的差，避免 x 接近零时相消
 
 * @param[in]  x  复数参数
 * @return     exp(x)-1
 */
cplx_t grt_cexpm1(cplx_t x);

/**
 * 计算 exp(-x*t) 在区间 [0, 1] 上对 t 的积分
 *
 * @param[in]  x  复数参数
 * @return     (1-exp(-x))/x，x=0 时取连续极限 1
 */
cplx_t grt_exp_integral(cplx_t x);
