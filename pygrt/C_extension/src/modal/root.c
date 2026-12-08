/**
 * @file   root.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-05
 * 
 *     搜寻久期函数零点
 * 
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "grt/common/model.h"
#include "grt/common/const.h"
#include "grt/common/search.h"
#include "grt/common/progressbar.h"

#include "grt/modal/root.h"
#include "grt/modal/root_delta.h"
#include "grt/modal/secular.h"

#define __DEBUG_SECULAR__  0

/** 黄金分割法确定局部极小值 */
static size_t grt_goldensection(
    MODEL1D_STATE *mstat, const real_t c1, const real_t c2, 
    const size_t iref, const DISPER_TYPE wtype,
    const real_t rtol, const real_t cgap, cplx_t *root_sec, real_t *root_c)
{
    // 细化阶段使用高精度矩阵计算
    GRT_USE_HIGH_PRECISION = true;

    real_t c[2] = {c1, c2};
    real_t x[2];
    x[0] = c[1] - GOLDEN_RATIO*(c[1] - c[0]);
    x[1] = c[0] + GOLDEN_RATIO*(c[1] - c[0]);
    cplx_t sec[2];
    real_t secABS[2];

    for(int i=0; i<2; ++i){
        grt_secular_function(mstat, x[i], iref, wtype, &sec[i]);
        secABS[i] = fabs(sec[i]);
    }
    size_t is=0;

    #if __DEBUG_SECULAR__ == 1
    fprintf(stderr, "# f=%f, root_sec2=%.9e%+.9ej|%.9e%+.9ej, c1=%.16e, c2=%.16e, dc=%.16e, root_c=%.9e, %d\n", 
            creal(mod1d->omega)/PI2, creal(sec[0]), cimag(sec[0]), creal(sec[1]), cimag(sec[1]), x[0], x[1], x[1]-x[0], 
            x[0], is);
    fflush(stderr);
    #endif
    
    do{
        if(secABS[1] > secABS[0]){
            c[1] = x[1];
            sec[1] = sec[0];
            secABS[1] = secABS[0];
            x[1] = x[0];
            x[0] = c[1] - GOLDEN_RATIO*(c[1] - c[0]);
            grt_secular_function(mstat, x[0], iref, wtype, &sec[0]);
            secABS[0] = fabs(sec[0]);
        } else {
            c[0] = x[0];
            sec[0] = sec[1];
            secABS[0] = secABS[1];
            x[0] = x[1];
            x[1] = c[0] + GOLDEN_RATIO*(c[1] - c[0]);
            grt_secular_function(mstat, x[1], iref, wtype, &sec[1]);
            secABS[1] = fabs(sec[1]);
        }

        if(secABS[0] < rtol && c[1] - c[0] < 0.5*cgap)  break;

        // 接近达到浮点数精度极限
        if(c[1] - c[0] < 1e-15)  break;

        ++is;
        #if __DEBUG_SECULAR__ == 1
        fprintf(stderr, "# f=%f, root_sec2=%.9e%+.9ej|%.9e%+.9ej, secABS=%.9e, c1=%.16e, c2=%.16e, dc=%.19e, root_c=%.9e, %d\n", 
            creal(mod1d->omega)/PI2, creal(sec[0]), cimag(sec[0]), creal(sec[1]), cimag(sec[1]), secABS[0], x[0], x[1], x[1]-x[0], 
            x[0], is);
        fflush(stderr);
        #endif
        
    } while(is < 800);

    #if __DEBUG_SECULAR__ == 1
    fprintf(stderr, "# f=%f, root_sec2=%.9e%+.9ej|%.9e%+.9ej, dc=%e, root_c=%.9e, %d\n", 
            creal(mod1d->omega)/PI2, creal(sec[0]), cimag(sec[0]), creal(sec[1]), cimag(sec[1]), x[1]-x[0], 
            x[0], is);
    fflush(stderr);
    #endif

    // 是否为零点
    if(secABS[0] < rtol){
        *root_sec = sec[0];
        *root_c = x[0];
        #if __DEBUG_SECULAR__ == 1
        fprintf(stderr, "#      f=%f, root_sec=%.9e%+.9ej, root_c=%.9e, %d\n", creal(mod1d->omega)/PI2, creal(sec[0]), cimag(sec[0]), x[0], is);
        fflush(stderr);
        #endif
    } else {
        *root_sec = -999.0;
        *root_c = -1.0;
    }

    // 恢复
    GRT_USE_HIGH_PRECISION = false;

    return is;
}


// ---------------------------------------------------------------------------------------------------
//                                   自适应采样寻找久期函数零点
// ---------------------------------------------------------------------------------------------------

/** 辛普森积分的区间范围 */
typedef enum {
    SIMPSON_As2H_A = -1,
    SIMPSON_A_Ap2H = 1,
    SIMPSON_Ap2H_Ap4H = 2,
    SIMPSON_A_ApH = 3,
    SIMPSON_ApH_Ap2H = 4
} SIMPSON_INTV;


// 区间结构体
typedef struct { 
    real_t x3[3];
    cplx_t F3[3]; 
} Interval;

// 区间栈结构体
typedef struct { 
    Interval *data; 
    int size; 
    int capacity; 
} IntervalStack;

/** 初始化区间栈 */
static void stack_init(IntervalStack *stack, int init_capacity) {
    stack->data = GRT_SAFE_MALLOC(init_capacity * sizeof(Interval));
    stack->size = 0;
    stack->capacity = init_capacity;
}

/** 从栈顶部压入元素 */
static void stack_push(IntervalStack *stack, Interval item) {
    // 扩容
    if(stack->size >= stack->capacity){
        stack->capacity *= 2;
        stack->data = GRT_SAFE_REALLOC(stack->data, stack->capacity * sizeof(Interval));
    }
    stack->data[stack->size++] = item;
}

/** 从栈顶部拿走元素 */
static Interval stack_pop(IntervalStack *stack) {
    if(stack->size == 0) {
        fprintf(stderr, "Pop from empty stack\n");
        exit(EXIT_FAILURE);
    }
    return stack->data[--stack->size];
}


/** 
 * 三点辛普森积分计算，基于区间内三个点的函数值，定义二次曲线，再根据stats定义积分区间,
 * 假设区间内三点为[a, a+h, a+2h]，stats的取值对应的积分区间为
 *    + stats = -1,  [a-2h, a]
 *    + stats = 1,   [a, a+2h]
 *    + stats = 2,   [a+2h, a+4h]
 *    + stats = 3,   [a, a+h]
 *    + stats = 4,   [a+h, a+2h]
 * 
 */
static cplx_t simpson(const Interval *item_pt, SIMPSON_INTV stats) {
    cplx_t Fint = 0.0;
    real_t len = item_pt->x3[2] -  item_pt->x3[0];
    const cplx_t *F3 = item_pt->F3;

    if(stats == SIMPSON_A_Ap2H){
        Fint = len * (F3[0] + 4.0*F3[1] + F3[2]) / 6.0;
    }
    else if(stats == SIMPSON_As2H_A){
        Fint = len * (19.0*F3[0] - 20.0*F3[1] + 7.0*F3[2]) / 6.0;
    }
    else if(stats == SIMPSON_Ap2H_Ap4H){
        Fint = len * (7.0*F3[0] - 20.0*F3[1] + 19.0*F3[2]) / 6.0;
    }
    else if(stats == SIMPSON_A_ApH){
        Fint = len * (5.0*F3[0] + 8.0*F3[1] - F3[2]) / 24.0;
    }
    else if(stats == SIMPSON_ApH_Ap2H){
        Fint = len * ( - F3[0] + 8.0*F3[1] + 5.0*F3[2]) / 24.0;
    }
    else{
        fprintf(stderr, "wrong simpson stats (%d).\n", stats);
        exit(EXIT_FAILURE);
    }

    return Fint;
}


/** 检查区间是否符合要求，返回True表示通过 */
static bool check_fit(
    const Interval *ptCitv, const Interval *ptCitvL, const Interval *ptCitvR, real_t tol)
{
    // 计算积分差异
    cplx_t S11, S12, S21, S22;

    real_t S_dif, S_ref;
    bool badtol = false;

    S11 = simpson(ptCitv, SIMPSON_A_ApH);
    S12 = simpson(ptCitv, SIMPSON_ApH_Ap2H);
    S21 = simpson(ptCitvL, SIMPSON_A_Ap2H);
    S22 = simpson(ptCitvR, SIMPSON_A_Ap2H);

    // 三个拟合规则(a,b,c)
    // (a)
    S_ref = fabs(S11 + S12 + S21 + S22);
    S_dif = fabs(S11 + S12 - S21 - S22);
    badtol = badtol || (S_dif/S_ref > tol);  // 有一个不合格就继续采样
    if(badtol)  goto BEFORE_RETURN;
    // (b)
    S_ref = fabs(S11 + S21);
    S_dif = fabs(S11 - S21);
    badtol = badtol || (S_dif/S_ref > tol);  // 有一个不合格就继续采样
    if(badtol)  goto BEFORE_RETURN;
    // (c)
    S_ref = fabs(S12 + S22);
    S_dif = fabs(S12 - S22);
    badtol = badtol || (S_dif/S_ref > tol);  // 有一个不合格就继续采样
    if(badtol)  goto BEFORE_RETURN;


    BEFORE_RETURN:
    return (! badtol);
}

// ---------------------------------------------------------------------------------------------------
//                                   使用自适应采样寻找久期函数零点
// ---------------------------------------------------------------------------------------------------

static void grt_adaptive_step_secular_roots(
    MODEL1D_STATE *mstat, EIGENV_INFO *eigmet, EIGENV *eigv, const size_t iref,
    const real_t *cpred, const size_t npred)
{
    MODEL1D physical = *mstat->mod1d;
    if(physical.botbound != GRT_BOUND_HALFSPACE){
        --physical.n;
    }

    cplx_t root_sec = -1.0;

    // 区间栈
    IntervalStack stack;
    stack_init(&stack, 64);
    
    // 初始化一个总区间
    Interval Citv;
    Interval last_Citv_right = {.x3 = {-1.0}};

    real_t cbegin = 0.0;
    if(! eigmet->manual_crange){
        cbegin = grt_secular_function_cbegin(mstat, iref, eigmet->wtype) + eigmet->vgap;
    }
    // 根据 cpred 在[cmin, cmax]之间初始化采样一些区间
    for(size_t i = 0; i < npred - 1; ++i){
        real_t c1 = GRT_MAX(cbegin, cpred[npred - i - 2]);
        real_t c2 = cpred[npred - i - 1];
        if(fabs(c2 - c1) < eigmet->cgap) continue;
        
        if(cbegin >= c2) break;

        Citv.x3[0] = c1;
        Citv.x3[1] = 0.5 * (c1 + c2);
        Citv.x3[2] = c2;
        for(size_t p = 0; p < 3; ++p){
            grt_secular_function(mstat, Citv.x3[p], iref, eigmet->wtype, &Citv.F3[p]);
        }
        stack_push(&stack, Citv);
    }

    real_t cmin = GRT_MAX(cbegin, cpred[0]);
    real_t cmax = cpred[npred - 1];

    // 记录第一个值
    if(eigmet->print_sec){
        fprintf(stdout, "# iref=%zu, f=%f, tol=%e, c1=%f, c2=%f\n", iref, creal(mstat->omega)/PI2, eigmet->satol, cmin, cmax);
        fprintf(stdout, "%.16e %.16e %.16e \n", Citv.x3[0], GRT_CMPLX_SPLIT(Citv.F3[0]));
    }

    cplx_t secCheck[6];
    real_t secAbsCheck[6];
    real_t cCheck[6];
    real_t dc, refdc, lastdc=9e30; 

    // 自适应采样
    // 注意这里是k值降序采样
    while(stack.size > 0) {
        // 阶数过多，提前退出
        // if(nroot >= maxnroot)  break;

        Citv = stack_pop(&stack);
        dc = Citv.x3[2] - Citv.x3[0];
        
        // 根据初始采样给出参考步长
        {
            size_t idx = grt_findLessEqualClosest_real_t(cpred, npred, Citv.x3[0]);
            if(idx == npred-1) idx--;
            refdc = GRT_MAX((cpred[idx+1] - cpred[idx])*1e-3, eigmet->cgap);
            // refdc = eigmet->cgap;
        }

        // 频散数组满载时，不必要在更高速（低波数）的区间搜索
        if(!eigmet->print_sec && eigv->n==eigmet->nmode && eigv->c_roots != NULL && Citv.x3[0] >= eigv->c_roots[eigv->n-1]) break;

        // 左右两个区间
        Interval Citv_left = { 
            .x3 = {
                Citv.x3[0], 
                (Citv.x3[0]+Citv.x3[1])*0.5, 
                Citv.x3[1]
            }, 
            .F3 = {0}, 
        };
        Interval Citv_right = { 
            .x3 = {
                Citv.x3[1], 
                (Citv.x3[1]+Citv.x3[2])*0.5, 
                Citv.x3[2]
            }, 
            .F3 = {0}, 
        };
        Citv_left.F3[0] = Citv.F3[0];
        Citv_left.F3[2] = Citv.F3[1];
        Citv_right.F3[0] = Citv.F3[1];
        Citv_right.F3[2] = Citv.F3[2];
        grt_secular_function(mstat, Citv_left.x3[1], iref, eigmet->wtype, &Citv_left.F3[1]);
        grt_secular_function(mstat, Citv_right.x3[1], iref, eigmet->wtype, &Citv_right.F3[1]);

        // 检查区间是否符合要求
        real_t goodtol = check_fit(&Citv, &Citv_left, &Citv_right, eigmet->satol);

        // 当且仅当 dk 在范围内时才判断 goodtol，否则对于较大dk一律划分子区间，较小dk一律结束区间
        if(dc > refdc && (!goodtol || dc > 2.0*lastdc)){
            // 推入右子区间（后进先出）
            stack_push(&stack, Citv_right);

            // 推入左子区间（先处理）
            stack_push(&stack, Citv_left);
        } else {
            
            lastdc = dc;

            // 由于栈的特性，最终记录的k值采样是按顺序的
            // 记录后四个采样值 
            if(eigmet->print_sec){
                for(int i=1; i<3; ++i){
                    fprintf(stdout, "%.16e %.16e %.16e \n", Citv_left.x3[i], GRT_CMPLX_SPLIT(Citv_left.F3[i]));
                }
                for(int i=1; i<3; ++i){
                    fprintf(stdout, "%.16e %.16e %.16e \n", Citv_right.x3[i], GRT_CMPLX_SPLIT(Citv_right.F3[i]));
                }
                continue;
            }
            
            // 找零点
            secCheck[0] = last_Citv_right.F3[1];
            secAbsCheck[0] = fabs(secCheck[0]);
            cCheck[0] = last_Citv_right.x3[1];
            real_t root_c = -1.0;
            for(int i=0; i<3; ++i){
                secCheck[i+1] = Citv_left.F3[i];
                secAbsCheck[i+1] = fabs(secCheck[i+1]);
                cCheck[i+1] = Citv_left.x3[i];
            }
            for(int i=1; i<3; ++i){
                secCheck[i+3] = Citv_right.F3[i];
                secAbsCheck[i+3] = fabs(secCheck[i+3]);
                cCheck[i+3] = Citv_right.x3[i];
            }
            
            // 检查零点，久期函数绝对值是否形成波谷
            // 假设6点中仅含有一个波谷
            bool isTrough = false;
            for(int i=2; i<6; ++i){
                if(cCheck[i] < 0.0)  continue;  // 未初始化的右边界点
                if(cCheck[i] < root_c)  continue;  // 该零点已搜索过

                isTrough = secAbsCheck[i-2] >= secAbsCheck[i-1] && secAbsCheck[i-1] <= secAbsCheck[i];
                if(!isTrough)  continue;

                grt_goldensection(
                    mstat, cCheck[i-2], cCheck[i], 
                    iref, eigmet->wtype, eigmet->rtol, eigmet->cgap, &root_sec, &root_c
                );

                if(root_c > 0.0 && !grt_check_vel_in_mod(&physical, root_c, eigmet->vgap)){
                    if(eigv->c_roots == NULL){
                        // 需初始化动态内存
                        eigv->c_roots = GRT_SAFE_REALLOC(eigv->c_roots, sizeof(real_t)*1);
                        eigv->c_roots[0] = root_c;
                        eigv->c_roots_iref = GRT_SAFE_REALLOC(eigv->c_roots_iref, sizeof(size_t)*1);
                        eigv->c_roots_iref[0] = iref;
                        eigv->n = 1;
                    } else {
                        // 排除很接近的值
                        size_t idx = grt_findClosest_real_t(eigv->c_roots, eigv->n, root_c);
                        if(fabs(root_c - eigv->c_roots[idx]) > eigmet->cgap){
                            size_t capacity = eigmet->nmode;
                            // 扩容动态内存
                            if(capacity <= 0){
                                capacity = eigv->n+1;
                            }
                            eigv->c_roots = GRT_SAFE_REALLOC(eigv->c_roots, sizeof(real_t)*capacity);
                            eigv->c_roots_iref = GRT_SAFE_REALLOC(eigv->c_roots_iref, sizeof(size_t)*capacity);

                            ssize_t pos = grt_insertOrdered(eigv->c_roots, &eigv->n, capacity, &root_c, sizeof(real_t), true, grt_compare_real_t);

                            // 更新对应 c_roots_iref
                            if(pos >= 0){
                                memmove(eigv->c_roots_iref+(pos+1), eigv->c_roots_iref+pos, (eigv->n-1 - pos)*sizeof(size_t));
                                eigv->c_roots_iref[pos] = iref;
                            }
                        } 
                    }
                }
            }
            
            last_Citv_right = Citv_right;
            
        } // END if
    } // END while

    GRT_SAFE_FREE_PTR(stack.data);
}


// ---------------------------------------------------------------------------------------------------
//                                   固定间隔采样寻找久期函数零点
// ---------------------------------------------------------------------------------------------------

static void grt_fixed_step_secular_roots(
    MODEL1D_STATE *mstat, EIGENV_INFO *eigmet, EIGENV *eigv, const size_t iref, 
    const real_t *cpred, const size_t npred)
{
    MODEL1D physical = *mstat->mod1d;
    if(physical.botbound != GRT_BOUND_HALFSPACE){
        --physical.n;
    }

    real_t cbegin = 0.0;
    if(! eigmet->manual_crange){ 
        cbegin = grt_secular_function_cbegin(mstat, iref, eigmet->wtype) + eigmet->vgap;
    }
    real_t cmin = GRT_MAX(cbegin, cpred[0]);
    real_t cmax = cpred[npred-1];
    real_t dc = eigmet->uniform_dc;

    cplx_t root_sec = -1.0;
    real_t root_c = 0.0;

    real_t c3[3] = {0};
    cplx_t f3[3] = {0};
    for(int i = 0; i < 2; ++i){
        c3[i] = cmin + dc*i;
        grt_secular_function(mstat, c3[i], iref, eigmet->wtype, &f3[i]);
    }
    c3[2] = c3[1] + dc;

    if(eigmet->print_sec){
        fprintf(stdout, "# iref=%zu, f=%f, dc=%e, c1=%f, c2=%f\n", iref, creal(mstat->omega)/PI2, eigmet->uniform_dc, cmin, cmax);
        fprintf(stdout, "%.16e %.16e %.16e \n", c3[0], GRT_CMPLX_SPLIT(f3[0]));
        fprintf(stdout, "%.16e %.16e %.16e \n", c3[1], GRT_CMPLX_SPLIT(f3[1]));
    }
    
    while(c3[2] < cmax) {
        grt_secular_function(mstat, c3[2], iref, eigmet->wtype, &f3[2]);

        if(eigmet->print_sec){
            fprintf(stdout, "%.16e %.16e %.16e \n", c3[2], GRT_CMPLX_SPLIT(f3[2]));
            goto UPDATE_C3_F3;
        }

        // 找零点
        bool isTrough = (fabs(f3[0]) >= fabs(f3[1])) && (fabs(f3[1]) <= fabs(f3[2]));
        if(! isTrough) goto UPDATE_C3_F3;

        grt_goldensection(
            mstat, c3[0], c3[2], 
            iref, eigmet->wtype, eigmet->rtol, eigmet->cgap, &root_sec, &root_c
        );

        if(root_c > 0.0 && !grt_check_vel_in_mod(&physical, root_c, eigmet->vgap)){
            if(eigv->c_roots == NULL){
                // 需初始化动态内存
                eigv->c_roots = GRT_SAFE_REALLOC(eigv->c_roots, sizeof(real_t)*1);
                eigv->c_roots[0] = root_c;
                eigv->c_roots_iref = GRT_SAFE_REALLOC(eigv->c_roots_iref, sizeof(size_t)*1);
                eigv->c_roots_iref[0] = iref;
                eigv->n = 1;
            } else {
                // 排除很接近的值
                size_t idx = grt_findClosest_real_t(eigv->c_roots, eigv->n, root_c);
                if(fabs(root_c - eigv->c_roots[idx]) > eigmet->cgap){
                    size_t capacity = eigmet->nmode;
                    // 扩容动态内存
                    if(capacity <= 0){
                        capacity = eigv->n+1;
                    }
                    eigv->c_roots = GRT_SAFE_REALLOC(eigv->c_roots, sizeof(real_t)*capacity);
                    eigv->c_roots_iref = GRT_SAFE_REALLOC(eigv->c_roots_iref, sizeof(size_t)*capacity);

                    ssize_t pos = grt_insertOrdered(eigv->c_roots, &eigv->n, capacity, &root_c, sizeof(real_t), true, grt_compare_real_t);

                    // 更新对应 c_roots_iref
                    if(pos >= 0){
                        memmove(eigv->c_roots_iref+(pos+1), eigv->c_roots_iref+pos, (eigv->n-1 - pos)*sizeof(size_t));
                        eigv->c_roots_iref[pos] = iref;
                    }
                } 
            }
        }
        
        UPDATE_C3_F3:
        for(int i = 0; i < 2; ++i){
            c3[i] = c3[i+1];
            f3[i] = f3[i+1];
        }
        c3[2] = c3[1] + dc;
    }
    
}


// 搜索零点的函数指针
typedef void (*SearchFunc)(
    MODEL1D_STATE *mstat, EIGENV_INFO *eigmet, EIGENV *eigv, const size_t iref, 
    const real_t *cpred, const size_t npred);

/** 根据 Fan et al. (2007) 的公式估计根数 */
real_t grt_get_approx_nroots(const MODEL1D *mod1d, const real_t freq, DISPER_TYPE wtype, const real_t cphase)
{
    real_t res = 0.0;
    for(size_t iy = mod1d->topbound == GRT_BOUND_HALFSPACE ? 1 : 0; iy + 1 < mod1d->n; ++iy){
        if(mod1d->Vb[iy] > 0.0 && cphase > mod1d->Vb[iy]){
            res += mod1d->Thk[iy]*sqrt(1.0/GRT_SQUARE(mod1d->Vb[iy]) - 1.0/GRT_SQUARE(cphase));
        }
        if(wtype == GRT_DISPERSION_RAYL && cphase > mod1d->Va[iy]){
            res += mod1d->Thk[iy]*sqrt(1.0/GRT_SQUARE(mod1d->Va[iy]) - 1.0/GRT_SQUARE(cphase));
        }
    }
    return 2.0*freq*res;
}

/** 指定某个层位的物性参数为半空间参数，计算均匀半空间中的Rayleigh波相速度 */
static real_t grt_halfspace_Rayleigh_croot(const MODEL1D_STATE *mstat, const size_t iref)
{
    real_t vp = mstat->mod1d->Va[iref];
    real_t vs = mstat->mod1d->Vb[iref];
    real_t xi2 = GRT_SQUARE(vs/vp);
    real_t eta = 0.0;

    // 初始猜想值 eta，从微偏离三次函数的局部极小值开始
    {
        real_t a = 3.0;
        real_t b = -16.0;
        real_t c = 8.0*(3.0 - 2.0*xi2);
        eta = b*b - 4.0*a*c;
        eta = (eta >= 0.0)? sqrt((- b - sqrt(eta))/(2.0*a)) * 0.9 : 0.9;
    }

    // 简单用一个牛顿迭代法求解
    for(size_t i = 0; i < 10; ++i){
        real_t eta2 = eta*eta;
        real_t eta4 = eta2*eta2;
        real_t eta6 = eta4*eta2;
        real_t f_val = eta6 - 8.0*eta4 + 8.0*(3.0 - 2.0*xi2)*eta2 - 16.0*(1.0 - xi2);
        real_t df_val = eta*(6.0*eta4 - 32.0*eta2 + 16.0*(3.0 - 2.0*xi2));

        if(fabs(df_val) < 1e-10)  break;

        real_t new_eta = eta - f_val / df_val;

        if(fabs(new_eta - eta) < 1e-8)  break;

        eta = new_eta;
    }

    // 部分 Vp/Vs 下牛顿迭代可能跳到非物理根，使用 0 < (c/Vs)^2 < 1 上的有界回退
    real_t x = eta*eta;
    real_t residual = ((x - 8.0)*x + 8.0*(3.0 - 2.0*xi2))*x - 16.0*(1.0 - xi2);
    if(!(eta > 0.0 && eta < 1.0) || fabs(residual) > 1e-8){
        real_t a = 0.0, b = 1.0;
        for(size_t i = 0; i < 60; ++i){
            x = 0.5*(a + b);
            real_t f = ((x - 8.0)*x + 8.0*(3.0 - 2.0*xi2))*x - 16.0*(1.0 - xi2);
            if(f > 0.0){
                b = x;
            } else {
                a = x;
            }
        }
        eta = sqrt(0.5*(a + b));
    }
    return eta * vs;
}


static real_t __stoneley_func(real_t eta2, real_t xi_p2, real_t xi_f2, real_t gamma)
{
    real_t A = sqrt(1.0 - eta2);           // sqrt(1 - c^2/vs^2)
    real_t P = sqrt(1.0 - xi_p2 * eta2);    // sqrt(1 - c^2/vp^2)
    real_t F = sqrt(1.0 - xi_f2 * eta2);    // sqrt(1 - c^2/vf^2)

    real_t R = (2.0 - eta2) * (2.0 - eta2) - 4.0 * A * P;
    real_t L = gamma * (eta2 * eta2) * P / F;

    return R + L;
}

/** 指定两个层位的物性参数为液体半空间-固体半空间参数，计算界面上的 Stoneley 波的相速度 */
static real_t grt_halfspace_Scholte_croot(const MODEL1D_STATE *mstat, const size_t iref_liquid, const size_t iref_solid)
{
    real_t vp = mstat->mod1d->Va[iref_solid];
    real_t vs = mstat->mod1d->Vb[iref_solid];
    real_t vf = mstat->mod1d->Va[iref_liquid];

    real_t rhof = mstat->mod1d->Rho[iref_liquid];
    real_t rhos = mstat->mod1d->Rho[iref_solid];

    real_t xi_p2 = (vs / vp) * (vs / vp);
    real_t xi_f2 = (vs / vf) * (vs / vf);
    real_t gamma = rhof / rhos;

    // 确定物理上限：c 必须小于 vs 和 vf
    real_t v_limit = (vf < vs) ? vf : vs;
    
    // 二分法区间 [low, high] (以 eta = c/vs 定义)
    real_t low = 0.001;   
    real_t high = (v_limit / vs) * (1.0 - 1e-14); // 极其靠近但绝不等于上限，防止 sqrt(0)
    real_t mid;

    real_t fhigh = __stoneley_func(high*high, xi_p2, xi_f2, gamma);
    real_t fmid;

    // 由于无法化简成多项式形式，需要二分迭代 (40次迭代可达到 1e-12 级别的精度)
    for (int i = 0; i < 40; ++i) {
        mid = (low + high) * 0.5;
        fmid = __stoneley_func(mid*mid, xi_p2, xi_f2, gamma);
        if (fmid * fhigh < 0.0) {
            low = mid;
        } else {
            high = mid;
        }
        
        if ((high - low) < 1e-12) break;

        // printf("i = %d, mid = %f, mid*vs=%f\n", i, mid, mid * vs);
    }

    // 纠正由于精度不够而导致的问题，此时相速度无限接近介质速度
    if(fabs(mid - low) < 1e-8)  mid = high;

    return mid * vs;
}



/** 将对单个频率的处理包装成函数，方便被其它函数并行调用 */
static void get_secular_roots_single_freq(MODEL1D_STATE *mstat, EIGENV_INFO *eigmet, EIGENV *eigv, SearchFunc searchfunc)
{
    MODEL1D *mod1d = mstat->mod1d;
    DISPER_TYPE wtype = eigmet->wtype;
    bool top_free = mod1d->topbound == GRT_BOUND_FREE;
    bool top_halfspace = mod1d->topbound == GRT_BOUND_HALFSPACE;
    bool free_plate = top_free && mod1d->botbound == GRT_BOUND_FREE;
    bool love_wave = wtype == GRT_DISPERSION_LOVE;
    bool search_roots = !eigmet->print_sec;

    // 根据经验公式确定初始采样
    real_t *cpred = NULL;
    size_t npred = 0;
    real_t freq = creal(mstat->omega)/PI2;
    real_t cmin=eigmet->cmin + eigmet->vgap;
    real_t cmax=eigmet->cmax - eigmet->vgap;
    if(cmin >= cmax){
        return;
    }
    real_t realN = grt_get_approx_nroots(mod1d, freq, wtype, cmax) + 1;
    real_t dc = (cmax - cmin) / realN;
    real_t c1, c2, rn1, rn2;
    c1 = cmin;
    rn1 = grt_get_approx_nroots(mod1d, freq, wtype, cmin);
    c2 = cmax;
    while(c1 < cmax){
        cpred = GRT_SAFE_REALLOC(cpred, sizeof(real_t)*(npred+1));
        cpred[npred++] = c1;
        c2 = GRT_MIN(c1 + dc, cmax);
        rn2 = grt_get_approx_nroots(mod1d, freq, wtype, c2);
        while(rn2 > 0.0 && fabs(rn2 - rn1) > 0.5){
            c2 = c1 + (c2 - c1)*0.5;
            rn2 = grt_get_approx_nroots(mod1d, freq, wtype, c2);
        }
        c1 = c2; rn1 = rn2;
    }
    cpred = GRT_SAFE_REALLOC(cpred, sizeof(real_t)*(npred+1));
    cpred[npred++] = c2;

    if(! eigmet->manual_crange){
        // 在 cpred 中补充首层半空间 Rayleigh 波的估计根
        if(eigmet->wtype == GRT_DISPERSION_RAYL)
        {
            // 自顶向下的第一个固体层
            size_t iy = 0;
            for(iy = 0; iy < mod1d->n; ++iy){
                if(! mod1d->isLiquid[iy]) break;
            }
            if(iy < mod1d->n){
                real_t target = grt_halfspace_Rayleigh_croot(mstat, iy);
                for(size_t j = 0; j < 2; ++j){
                    if(target > cmin && target < cmax){
                        cpred = GRT_SAFE_REALLOC(cpred, sizeof(real_t)*(npred+1));
                        grt_insertOrdered(cpred, &npred, npred+1, &target, sizeof(real_t), true, grt_compare_real_t);
                    }
                    target *= 0.95;
                }
            }
        }
        // 在 cpred 中补充 Scholte 波的估计根
        if(eigmet->wtype == GRT_DISPERSION_RAYL){
            for(size_t iy = 0; iy < mod1d->n - 1; ++iy){
                bool *isLiquid = mod1d->isLiquid;
                bool il1 = isLiquid[iy];
                bool il2 = isLiquid[iy+1];
                if(il1 ^ il2){
                    size_t iref_liquid, iref_solid;
                    iref_liquid = iref_solid = iy;
                    if(il1){
                        iref_solid++;
                    } else {
                        iref_liquid++;
                    }
                    real_t target = grt_halfspace_Scholte_croot(mstat, iref_liquid, iref_solid);
                    cpred = GRT_SAFE_REALLOC(cpred, sizeof(real_t)*(npred+2));
                    grt_insertOrdered(cpred, &npred, npred+1, &target, sizeof(real_t), true, grt_compare_real_t);
                    target *= 0.95;
                    grt_insertOrdered(cpred, &npred, npred+1, &target, sizeof(real_t), true, grt_compare_real_t);
                }
            }
        }
    }

    // 两端自由且所有有限层的 Vs 相同时，常位移 SH 基阶精确位于介质波速
    // 该分支不适用避开介质波速的普通搜根规则
    if(search_roots && love_wave && free_plate){
        real_t velocity = mod1d->Vb[0];
        bool constant_vs = velocity > 0.0;
        for(size_t layer = 1; layer + 1 < mod1d->n; ++layer){
            constant_vs = constant_vs && mod1d->Vb[layer] == velocity;
        }
        if(constant_vs && velocity >= eigmet->cmin && velocity <= eigmet->cmax){
            eigv->c_roots = GRT_SAFE_MALLOC(sizeof(real_t));
            eigv->c_roots_iref = GRT_SAFE_CALLOC(1, sizeof(size_t));
            eigv->c_roots[0] = velocity;
            eigv->n = 1;
        }
    }

    // 如果手动指定了 iref， 则直接调用
    if(eigmet->manual_iref){
        searchfunc(mstat, eigmet, eigv, eigmet->iref, cpred, npred);
        goto FINISH;
    }

    size_t iref = 0; // 指定 GRT 久期函数的参考层

    size_t nlay = mod1d->n;
    real_t *Va = mod1d->Va;
    real_t *Vb = mod1d->Vb;
    bool *isLiquid = mod1d->isLiquid;

    size_t first_reference = top_halfspace && nlay > 2 ? 1 : 0;
    bool searched_bottom = false;

    // 单独讨论首层
    if(eigmet->wtype == GRT_DISPERSION_RAYL){
        searchfunc(mstat, eigmet, eigv, first_reference, cpred, npred);
        searched_bottom = first_reference + 2 == nlay;
    } 
    else if(eigmet->wtype == GRT_DISPERSION_LOVE){
        // Love 波
        // 从顶至下的第一个固体层
        for(iref = first_reference; iref < nlay; ++iref){
            if(! isLiquid[iref])  break;
        }
        if(iref == nlay - 1){
            GRTRaiseError("Love wave can't exist in the model with full liquid.");
        }
        searchfunc(mstat, eigmet, eigv, iref, cpred, npred);
        searched_bottom = iref + 2 == nlay;
    }
    else {
        GRTRaiseError("Wrong execution.");
    }

    // 检查低速层
    for(iref = 1; iref < nlay-1; ++iref){
        bool match = false;
        real_t va1, va2, va3;
        real_t vb1, vb2, vb3;
        bool il1, il2;
        va1 = Va[iref-1];
        vb1 = Vb[iref-1];
        il1 = isLiquid[iref-1];
        va2 = Va[iref];
        vb2 = Vb[iref];
        il2 = isLiquid[iref];
        va3 = Va[iref+1];
        vb3 = Vb[iref+1];

        // 对于 Love 波跳过液体层
        if(eigmet->wtype == GRT_DISPERSION_LOVE && isLiquid[iref]){
            continue;
        }

        // 形成低速层
        if(va1 > va2 && va2 <= va3)  match = true;
        else if(vb1 > vb2 && vb2 <= vb3)  match = true;
        // 固液分界面
        else if((il1 ^ il2) == 1)  match = true;

        if(match){
            searchfunc(mstat, eigmet, eigv, iref, cpred, npred);
            searched_bottom = searched_bottom || iref + 2 == nlay;
        }
    }

    // 有限底界面还可支持底面局域模态，即使该层并非低速层也需要搜索
    if(mod1d->botbound == GRT_BOUND_FREE && !searched_bottom){
        searchfunc(mstat, eigmet, eigv, nlay - 2, cpred, npred);
    }

    // TODO
    // 对于液固界面这类特殊情况，模型底层的久期函数也得考虑
    // 目前临时的一个方法是在创建模型文件时为底层再添加一层物性相同的层
    // 从而不会跳过“底层”的久期函数

FINISH:
    GRT_SAFE_FREE_PTR(cpred);
}


void grt_get_secular_roots(MODEL1D *mod1d, EIGENV_INFO *eigmet, const bool print_progressbar)
{
    real_t *freqs = eigmet->freqs;
    size_t nf = eigmet->nf;

    SearchFunc searchfunc = NULL;
    if(eigmet->uniform_dc > 0.0){
        searchfunc = grt_fixed_step_secular_roots;
    } else {
        searchfunc = grt_adaptive_step_secular_roots;
    }

    bool top_halfspace = mod1d->topbound == GRT_BOUND_HALFSPACE;
    bool bottom_halfspace = mod1d->botbound == GRT_BOUND_HALFSPACE;
    bool default_boundary = mod1d->topbound == GRT_BOUND_FREE && bottom_halfspace;
    bool use_opt = eigmet->use_opt;
    size_t nmaterial = bottom_halfspace ? mod1d->n : mod1d->n - 1;
    for(size_t i = 0; i < nmaterial; ++i){
        use_opt = use_opt && !mod1d->isLiquid[i];
    }

    // 仅 GRT 久期函数支持指定参考层，索引对应未插入虚拟层的原模型
    if(eigmet->manual_iref){
        if(use_opt){
            GRTRaiseError("A reference layer (-X+i) requires the GRT secular function. Add -G for solid models.");
        }
        if(eigmet->iref >= mod1d->n){
            GRTRaiseError("iref(%zu) is out of bound, requires iref < layers (%zu).",
                eigmet->iref, mod1d->n);
        }
        bool last_layer = eigmet->iref + 1 == mod1d->n;
        bool upper_halfspace_reference = top_halfspace && mod1d->n > 2 && eigmet->iref == 0;
        bool outside_reference = last_layer || upper_halfspace_reference;
        if(!default_boundary && mod1d->n > 1 && outside_reference){
            GRTRaiseError("The GRT reference layer must lie inside the bounded model.");
        }
        if(eigmet->wtype == GRT_DISPERSION_LOVE && mod1d->isLiquid[eigmet->iref]){
            GRTRaiseError("iref(%zu) is in liquid, which is illegal for Love waves.", eigmet->iref);
        }
    }

    // GRT 搜根已确定参考层，始终保留并输出；优化算法才由调用方选择是否补建
    if(!use_opt){
        eigmet->build_iref = true;
    }

    if(eigmet->satol == 0.0){
        eigmet->satol = use_opt ? GRT_EIGENV_DELTA_SATOL : GRT_EIGENV_SATOL;
    }
    if(eigmet->cgap == 0.0){
        eigmet->cgap = use_opt ? GRT_EIGENV_DELTA_CGAP : GRT_EIGENV_CGAP;
    }
    if(!(eigmet->satol > 0.0 && eigmet->satol < 1.0) || !(eigmet->cgap > 0.0)){
        GRTRaiseError("Adaptive tolerance must be between zero and one, and root gap must be positive.");
    }

    mod1d->omgref = PI2*freqs[nf-1];
    
    // 进度条变量 
    int progress=0;

#define __CALL_SECULAR_ROOT(mstat, iw) \
    grt_update_mod1d_state_omega(mstat, PI2*freqs[iw], true); \
    if(!use_opt){ \
        get_secular_roots_single_freq(mstat, eigmet, eigmet->eigv+iw, searchfunc); \
    } else { \
        grt_delta_roots_single_freq(mstat, eigmet, eigmet->eigv+iw); \
    }

    if(eigmet->print_sec){
        MODEL1D_STATE *mstat = grt_init_mod1d_state(mod1d);
        __CALL_SECULAR_ROOT(mstat, 0);
        eigmet->neval = mstat->neval;
        grt_free_mod1d_state(mstat);
        goto FINISH;
    }

    size_t neval = 0;

    // 外层已并行时内部串行，否则按频率并行
    #pragma omp parallel for if(!omp_in_parallel()) schedule(guided) default(shared)
    for(size_t iw = 0; iw < nf; ++iw){
        MODEL1D_STATE *mstat = grt_init_mod1d_state(mod1d);
        __CALL_SECULAR_ROOT(mstat, iw);

        // 累计计算次数并更新进度条
        #pragma omp critical
        {
            neval += mstat->neval;
            progress++;
            if(print_progressbar){
                grt_printprogressBar("Computing Dispersion: ", progress*100/nf);
            }
        }
        grt_free_mod1d_state(mstat);
    }

    eigmet->neval = neval;

    FINISH:
    return;
}


void grt_compute_eigenv(MODEL1D *mod1d, EIGENV_INFO *eigmet, bool print_progressbar)
{
    bool top_halfspace = mod1d->topbound == GRT_BOUND_HALFSPACE;
    bool bottom_halfspace = mod1d->botbound == GRT_BOUND_HALFSPACE;
    bool finite_model = !top_halfspace && !bottom_halfspace;
    bool default_boundary = mod1d->topbound == GRT_BOUND_FREE && bottom_halfspace;
    bool all_solid = true;
    size_t nmaterial = bottom_halfspace ? mod1d->n : mod1d->n - 1;
    for(size_t i = 0; i < nmaterial; ++i){
        all_solid = all_solid && !mod1d->isLiquid[i];
    }
    if(!default_boundary && !all_solid){
        GRTRaiseError("Nondefault dispersion boundaries require an all-solid model.");
    }
    if(!bottom_halfspace && mod1d->n < 2){
        GRTRaiseError("A finite bottom requires at least one finite layer and a final model row.");
    }
    if(finite_model && !eigmet->manual_crange){
        GRTRaiseError("Finite models require an explicit phase-velocity range (-V<cmin>/<cmax>).");
    }
    if(eigmet->manual_crange){
        if(eigmet->cmin < 0.0 || eigmet->cmin >= eigmet->cmax){
            GRTRaiseError("Invalid phase-velocity search range.");
        }
    }
    else {
        // 取 S 波速度范围为搜索范围
        real_t vbmin = 9.9e30;  // 最小 S 波速度
        for(size_t i = 0; i < nmaterial; ++i){
            real_t va = mod1d->Va[i];
            real_t vb = mod1d->Vb[i];
            vbmin = GRT_MIN(vbmin, (vb > 0.0)? vb : va);
        }
        real_t vbn = mod1d->Vb[mod1d->n-1];  // 半空间速度
        if(vbn == 0.0){
            vbn = mod1d->Va[mod1d->n-1];
        }

        // 如果存在上层固体、下层液体的情况，设置 vbmin 为极小非零值
        for(size_t i = 0; i + 1 < nmaterial; ++i){
            if( ! mod1d->isLiquid[i] && mod1d->isLiquid[i+1]){
                vbmin *= 1e-3;
                break;
            }
        }

        if(all_solid && eigmet->wtype == GRT_DISPERSION_RAYL){
            // Rayleigh 基阶可低于所有层的 Vs，均匀半空间同样允许计算
            for(size_t i = 0; i < nmaterial; ++i){
                vbmin = GRT_MIN(vbmin, 0.95*grt_halfspace_Rayleigh_croot(&(MODEL1D_STATE){.mod1d = mod1d}, i));
            }
        }

        if(vbmin >= vbn && !all_solid){
            GRTRaiseError("minimum velocity (vbmin=%f) >= halfspace velocity (vbn=%f).", vbmin, vbn);
        }

        if(top_halfspace){
            vbn = bottom_halfspace ? GRT_MIN(vbn, mod1d->Vb[0]) : mod1d->Vb[0];
        }
        eigmet->cmin = vbmin;
        eigmet->cmax = vbn;
    }

    // SH 能量的变分下界为实际介质中的最小 Vs，有限底部的占位层不参与
    if(all_solid && eigmet->wtype == GRT_DISPERSION_LOVE){
        real_t vsmin = mod1d->Vb[0];
        for(size_t i = 1; i < nmaterial; ++i){
            vsmin = GRT_MIN(vsmin, mod1d->Vb[i]);
        }
        eigmet->cmin = GRT_MAX(eigmet->cmin, vsmin);
    }
    // 非泄漏模态必须在每一个半空间中衰减，有限边界不引入波速上限
    real_t cutoff = 9.9e30;
    for(size_t end = 0; end < 2; ++end){
        bool halfspace = end == 0 ? top_halfspace : bottom_halfspace;
        size_t i = end == 0 ? 0 : mod1d->n - 1;
        if(halfspace){
            real_t speed = mod1d->isLiquid[i] ? mod1d->Va[i] : mod1d->Vb[i];
            if(eigmet->wtype == GRT_DISPERSION_RAYL){
                speed = GRT_MIN(speed, mod1d->Va[i]);
            }
            cutoff = GRT_MIN(cutoff, speed);
        }
    }
    eigmet->cmax = GRT_MIN(eigmet->cmax, cutoff);
    grt_get_secular_roots(mod1d, eigmet, print_progressbar);
    if(eigmet->print_sec){
        return;
    }

    // 搜根结束后记录实际阶数，供内存接口和文件接口共同使用
    size_t nmode = 0;
    for(size_t iw = 0; iw < eigmet->nf; ++iw){
        nmode = GRT_MAX(nmode, eigmet->eigv[iw].n);
    }
    eigmet->nmode = nmode;
    eigmet->modes = GRT_SAFE_CALLOC(nmode, sizeof(size_t));
    for(size_t ic = 0; ic < nmode; ++ic){
        eigmet->modes[ic] = ic;
    }
}
