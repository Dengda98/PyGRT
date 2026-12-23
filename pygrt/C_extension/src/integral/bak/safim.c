/**
 * @file   safim.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-4-27
 * 
 * 以下代码实现的是自适应Filon积分，参考：
 * 
 *         Chen, X., and H. Zhang (2001). An Efficient Method for Computing Green’s Functions 
 *         for a Layered Half-Space at Large Epicentral Distances, Bulletin of the Seismological 
 *         Society of America 91, no. 4, 858–869, doi: 10.1785/0120000113.
 * 
 */


#include <stdio.h> 
#include <complex.h>
#include <stdlib.h>
#include <string.h>

#include "grt/integral/bak/safim.h"
#include "grt/integral/bak/quadratic.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/bak/converg/converg.h"
#include "grt/integral/iostats.h"
#include "grt/common/const.h"
#include "grt/common/model.h"


#define REF_AMP_SCALE  1e-6  ///< 限制低振幅区间的相对误差，避免过度采样
#define SA_MIN_DK      1e-7  ///< 自适应划分区间的最小波数间隔


// 区间结构体
typedef struct { 
    real_t k3[3];
    cplxChnlGrid F3[3]; 
    cplxChnlGrid Fz3[3]; 
} KInterval;

// 区间栈结构体
typedef struct { 
    KInterval *data; 
    size_t size; 
    size_t capacity; 
} KIntervalStack;

/** 初始化区间栈 */
static void stack_init(KIntervalStack *stack, size_t init_capacity) {
    stack->data = GRT_SAFE_MALLOC(init_capacity * sizeof(KInterval));
    stack->size = 0;
    stack->capacity = init_capacity;
}

/** 从栈顶部压入元素 */
static void stack_push(KIntervalStack *stack, KInterval item) {
    // 扩容
    if(stack->size >= stack->capacity){
        stack->capacity *= 2;
        stack->data = GRT_SAFE_REALLOC(stack->data, stack->capacity * sizeof(KInterval));
    }
    stack->data[stack->size++] = item;
}

/** 从栈顶部拿走元素 */
static KInterval stack_pop(KIntervalStack *stack) {
    if(stack->size == 0) {
        GRTRaiseError("Pop from empty stack\n");
    }
    return stack->data[--stack->size];
}


/**
 * 仅在采样判据中消去深度导数多出的一阶 k，单力源和矩源采用相同的尺度
 *
 * @param[in]  itv    采样区间
 * @param[in]  i      区间内的采样点下标
 * @param[in]  im     震源下标
 * @param[in]  c      核函数分量下标
 * @param[in]  isuiz  是否检查深度导数
 */
static inline cplx_t fit_value(const KInterval *itv, int i, int im, int c, bool isuiz)
{
    return isuiz ? itv->Fz3[i][im][c] / itv->k3[i] : itv->F3[i][im][c];
}

/**
 * 按震源类型更新拟合判据使用的最大振幅
 *
 * @param[in]      itv        采样区间
 * @param[in]      i          新增采样点下标
 * @param[in]      isuiz      是否检查深度导数
 * @param[in,out]  maxabsQWV  各类震源的最大振幅
 */
static void get_maxabsQWV(const KInterval *itv, int i, bool isuiz, real_t maxabsQWV[GRT_GTYPES_MAX])
{
    GRT_LOOP_ChnlGrid(im, c){
        int igtyp = GRT_SRC_M_GTYPES[im];
        real_t amp = cabs(fit_value(itv, i, im, c, isuiz));
        maxabsQWV[igtyp] = GRT_MAX(maxabsQWV[igtyp], amp);
    }
}

/**
 * 比较细分前后整个区间及左右半区间的辛普森积分，三者均满足精度要求时停止细分
 *
 * @param[in]  left       左子区间
 * @param[in]  right      右子区间
 * @param[in]  isuiz      是否检查深度导数
 * @param[in]  maxabsQWV  各类震源的最大振幅
 * @param[in]  tol        自适应采样精度
 */
static bool check_fit(const KInterval *left, const KInterval *right, bool isuiz, const real_t maxabsQWV[GRT_GTYPES_MAX], real_t tol)
{
    GRT_LOOP_ChnlGrid(im, c){
        if(GRT_SRC_M_ORDERS[im] == 0 && GRT_QWV_CODES[c] == 'v'){
            continue;
        }

        // 两个子区间共用中点，父区间的三个采样值为 f0, f2, f4
        cplx_t f0 = fit_value(left,  0, im, c, isuiz);
        cplx_t f1 = fit_value(left,  1, im, c, isuiz);
        cplx_t f2 = fit_value(left,  2, im, c, isuiz);
        cplx_t f3 = fit_value(right, 1, im, c, isuiz);
        cplx_t f4 = fit_value(right, 2, im, c, isuiz);

        // 记 fi = F(ki)，各项均约去半区间长度 k2 - k0
        cplx_t S11 = (5.0*f0 + 8.0*f2 - f4) / 12.0;  // 用父区间的 k0, k2, k4 插值，在左半区间 [k0, k2] 上积分
        cplx_t S12 = (5.0*f4 + 8.0*f2 - f0) / 12.0;  // 用父区间的 k0, k2, k4 插值，在右半区间 [k2, k4] 上积分
        cplx_t S21 = (f0 + 4.0*f1 + f2) / 6.0;       // 用左子区间的 k0, k1, k2 在 [k0, k2] 上做辛普森积分
        cplx_t S22 = (f2 + 4.0*f3 + f4) / 6.0;       // 用右子区间的 k2, k3, k4 在 [k2, k4] 上做辛普森积分

        real_t ref_amp = REF_AMP_SCALE * maxabsQWV[GRT_SRC_M_GTYPES[im]];
        bool low = cabs(f0) < ref_amp && cabs(f1) < ref_amp && cabs(f2) < ref_amp && cabs(f3) < ref_amp && cabs(f4) < ref_amp;
        real_t ref_all, ref_left, ref_right;
        if(low){
            ref_all   = 2.0*ref_amp;
            ref_left  = ref_amp;
            ref_right = ref_amp;
        } else {
            ref_all   = cabs(S11 + S12 + S21 + S22);
            ref_left  = cabs(S11 + S21);
            ref_right = cabs(S12 + S22);
        }
        if(cabs(S11 + S12 - S21 - S22) > tol*ref_all || cabs(S11 - S21) > tol*ref_left || cabs(S12 - S22) > tol*ref_right){
            return false;
        }
    }
    return true;
}

/** 单个积分项的二次振幅 a*k^2 + b*k + c */
typedef struct {
    cplx_t a;  ///< 二次项系数
    cplx_t b;  ///< 一次项系数
    cplx_t c;  ///< 常数项
} SAFIM_QUAD;

typedef SAFIM_QUAD SAFIM_FIT[GRT_SRC_M_NUM][GRT_INTEG_NUM];  ///< 各震源的四个积分项，与 cplxIntegGrid 顺序一致

/**
 * 按波数拟合普通项和近场项的振幅，所有震中距共用
 *
 * @param[in]   k3    三个采样波数
 * @param[in]   QWV3  位移核或深度导数核
 * @param[out]  fit   各积分项的二次拟合系数
 */
static void fit_amplitude(const real_t k3[3], const cplxChnlGrid QWV3[3], SAFIM_FIT fit)
{
    real_t root[3];
    for(int d = 0; d < 3; ++d){
        root[d] = sqrt(k3[d]);
    }
    for(int im = 0; im < GRT_SRC_M_NUM; ++im){
        bool force = GRT_SRC_M_INDEX_IS_FORCE(im);
        int m = GRT_SRC_M_ORDERS[im];
        cplx_t f[GRT_INTEG_NUM][3];
        for(int d = 0; d < 3; ++d){
            // 单力源已含测度 k，近场项比普通项少一阶 k，1/r 留到积分时计入
            const cplx_t *qwv = QWV3[d][im];
            real_t scale = force ? 1.0/root[d] : root[d];
            f[0][d] = qwv[0] * scale;
            f[2][d] = qwv[1] * scale;
            if(m > 0){
                real_t denom = force ? k3[d]*root[d] : root[d];
                f[1][d] = (qwv[0] + qwv[2]) / denom;
                f[3][d] = qwv[2] * scale;
            }
        }
        for(int v = 0; v < GRT_INTEG_NUM; ++v){
            if(m == 0 && v != 0 && v != 2){
                continue;
            }
            SAFIM_QUAD *q = &fit[im][v];
            grt_quad_term(k3, f[v], &q->a, &q->b, &q->c);
        }
    }
}

/**
 * 计算二次振幅乘 cos(kr - (2m+1)*PI/4) 的积分，径向导数的振幅多乘一个 k
 *
 * @param[in]  q       二次拟合系数
 * @param[in]  modr    相位对应的 Bessel 阶数
 * @param[in]  r       震中距
 * @param[in]  k1      区间左端点
 * @param[in]  k2      区间右端点
 * @param[in]  radial  是否计算径向导数
 */
static cplx_t integrate_quad_cos(const SAFIM_QUAD *q, int modr, real_t r, real_t k1, real_t k2, bool radial)
{
    cplx_t a = q->a, b = q->b, c = q->c;
    real_t s1, s2, c1, c2;
    real_t k1r = k1*r;
    real_t k2r = k2*r;
    real_t phi = (2.0*modr+1.0)/4.0 * PI;
    s1 = sin(k1r-phi);   c1 = cos(k1r-phi);
    s2 = sin(k2r-phi);   c2 = cos(k2r-phi);

    cplx_t res;
    if(!radial){
        res = + 2.0*a*(s1 - s2) / (r*r*r)
              + ( -a*k1*k1*s1 + a*k2*k2*s2 - b*k1*s1 + b*k2*s2 - c*s1 + c*s2 ) / r
              + ( -2.0*a*k1*c1 + 2.0*a*k2*c2 - b*c1 + b*c2 ) / (r*r);
    } else {
        real_t rr = r*r;
        real_t rrr = rr*r;
        real_t rrrr = rrr*r;
        real_t kk1 = k1*k1;
        real_t kk2 = k2*k2;
        real_t kkk1 = kk1*k1;
        real_t kkk2 = kk2*k2;
        res = + 6.0*a*(c1 - c2) / rrrr
              + ( -a*kkk1*s1 + a*kkk2*s2 -b*kk1*s1 + b*kk2*s2 - c*k1*s1 + c*k2*s2 ) / r
              + ( -3.0*a*kk1*c1 + 3.0*a*kk2*c2 - 2.0*b*k1*c1 + 2.0*b*k2*c2 - c*c1 + c*c2 ) / rr
              + 2.0*( 3.0*a*k1*s1 - 3.0*a*k2*s2 + b*s1 - b*s2 ) / rrr;
    }
    return res;
}

/**
 * 由已拟合的振幅组装一个震中距上的积分，径向导数复用位移的拟合系数
 *
 * @param[in]   k3        三个采样波数
 * @param[in]   r         震中距
 * @param[in]   fit       各积分项的二次拟合系数
 * @param[in]   calc_uir  是否计算径向导数
 * @param[out]  SUM       当前区间的积分值
 */
static void integrate_fit(const real_t k3[3], real_t r, const SAFIM_FIT fit, bool calc_uir, cplxIntegGrid SUM)
{
    // 大 kr 时用 -k*J_{m+1} 近似 J_m 的径向导数，近场项同样忽略 1/r^2 次阶项
    int shift = calc_uir;
    real_t sign = calc_uir ? -1.0 : 1.0;
    for(int im = 0; im < GRT_SRC_M_NUM; ++im){
        int m = GRT_SRC_M_ORDERS[im];
        const SAFIM_QUAD *q = fit[im];
        SUM[im][2] = sign * integrate_quad_cos(&q[2], m+shift, r, k3[0], k3[2], calc_uir);
        if(m == 0){
            SUM[im][0] = -sign * integrate_quad_cos(&q[0], 1+shift, r, k3[0], k3[2], calc_uir);
            SUM[im][1] = SUM[im][3] = 0.0;
        } else {
            SUM[im][0] =  sign     * integrate_quad_cos(&q[0], m-1+shift, r, k3[0], k3[2], calc_uir);
            SUM[im][1] = -sign*m/r * integrate_quad_cos(&q[1], m+shift,   r, k3[0], k3[2], calc_uir);
            SUM[im][3] = -sign     * integrate_quad_cos(&q[3], m-1+shift, r, k3[0], k3[2], calc_uir);
        }
    }
}

void grt_int_Pk_sa_filon(const real_t k3[3], real_t r, const cplxChnlGrid QWV3[3], bool calc_uir, cplxIntegGrid SUM)
{
    SAFIM_FIT fit;
    fit_amplitude(k3, QWV3, fit);
    integrate_fit(k3, r, fit, calc_uir, SUM);
}


/**
 * 在各震中距上累加一个二次插值区间的积分
 *
 * @param[in]      itv    已通过拟合检查的区间
 * @param[in]      dk0    积分外部统一乘入的波数间隔
 * @param[in]      nr     震中距数量
 * @param[in]      rs     震中距数组
 * @param[in,out]  K      波数积分结果
 */
static void accumulate_safim(const KInterval *itv, real_t dk0, size_t nr, const real_t *rs, K_INTEG *K)
{
    SAFIM_FIT fit, fit_z;
    fit_amplitude(itv->k3, itv->F3, fit);
    if(K->calc_upar){
        fit_amplitude(itv->k3, itv->Fz3, fit_z);
    }

    for(size_t ir = 0; ir < nr; ++ir){
        real_t r = rs[ir];
        real_t scale = sqrt(2.0/(PI*r)) / dk0;
        integrate_fit(itv->k3, r, fit, false, K->SUM);
        grt_accumulate_grid(K->SUM, scale, K->sumJ[ir]);
        if(K->calc_upar){
            integrate_fit(itv->k3, r, fit_z, false, K->SUM);
            grt_accumulate_grid(K->SUM, scale, K->sumJz[ir]);
            integrate_fit(itv->k3, r, fit, true, K->SUM);
            grt_accumulate_grid(K->SUM, scale, K->sumJr[ir]);
        }
    }
}


real_t grt_sa_filon_integ(
    MODEL1D_STATE *mstat, real_t k0, real_t dk0, real_t tol, real_t kmax,
    size_t nr, const real_t *rs, const GRT_CONVERG_METHODS *converg, K_INTEG *K, FILE *fstats[2], GRT_KernelFunc kerfunc)
{
    if(k0 >= kmax){
        return k0;
    }

    // 区间栈
    KIntervalStack stack;
    stack_init(&stack, 64);

    // 在初始区间的两端和中点计算原核，按震源类型统计最大振幅
    KInterval Kitv = {.k3 = {k0, (k0 + kmax)*0.5, kmax}};
    real_t maxabsQWV[GRT_GTYPES_MAX] = {0};
    real_t maxabsQWV_uiz[GRT_GTYPES_MAX] = {0};
    for(int i = 0; i < 3; ++i){
        kerfunc(mstat, Kitv.k3[i], Kitv.F3[i], K->calc_upar, Kitv.Fz3[i]);
        get_maxabsQWV(&Kitv, i, false, maxabsQWV);
        if(K->calc_upar){
            get_maxabsQWV(&Kitv, i, true, maxabsQWV_uiz);
        }
    }
    stack_push(&stack, Kitv);

    // 自适应采样在 SAM 或 DCM 扣除之前进行
    while(stack.size > 0) {
        Kitv = stack_pop(&stack);

        // 子区间复用父区间的端点和中点，仅计算两个新的中点
        KInterval children[2] = {0};
        for(int i = 0; i < 2; ++i){
            KInterval *child = &children[i];
            child->k3[0] = Kitv.k3[i];
            child->k3[1] = (Kitv.k3[i] + Kitv.k3[i+1])*0.5;
            child->k3[2] = Kitv.k3[i+1];
            memcpy(child->F3[0], Kitv.F3[i], sizeof(cplxChnlGrid));
            memcpy(child->F3[2], Kitv.F3[i+1], sizeof(cplxChnlGrid));
            if(K->calc_upar){
                memcpy(child->Fz3[0], Kitv.Fz3[i], sizeof(cplxChnlGrid));
                memcpy(child->Fz3[2], Kitv.Fz3[i+1], sizeof(cplxChnlGrid));
            }
            kerfunc(mstat, child->k3[1], child->F3[1], K->calc_upar, child->Fz3[1]);
            get_maxabsQWV(child, 1, false, maxabsQWV);
            if(K->calc_upar){
                get_maxabsQWV(child, 1, true, maxabsQWV_uiz);
            }
        }

        // 使用普通核函数判断是否继续细分，近场项沿用相同分段进行积分
        bool goodtol = check_fit(&children[0], &children[1], false, maxabsQWV, tol);
        if(K->calc_upar){
            goodtol = goodtol && check_fit(&children[0], &children[1], true, maxabsQWV_uiz, tol);
        }
        
        // 区间不符合要求，且采样间隔还足够继续细分
        if(!goodtol && (Kitv.k3[1] - Kitv.k3[0] > SA_MIN_DK)){
            // 推入右子区间（后进先出）
            stack_push(&stack, children[1]);
            // 推入左子区间（先处理）
            stack_push(&stack, children[0]);
        } else {
            // 先左后右记录新采样值，跳过已记录的左端点
            if(fstats != NULL && fstats[0] != NULL){
                for(int i = 0; i < 2; ++i){
                    const cplxChnlGrid *F = K->calc_upar ? children[i].Fz3 : children[i].F3;
                    for(int j = 1; j < 3; ++j){
                        grt_write_stats(fstats[0], children[i].k3[j], F[j]);
                    }
                }
            }
            // 仅在区间确定后扣除渐近项，拟合检查用的子区间中点只在输出时处理
            for(int i = 0; i < 3; ++i){
                grt_converg_modify_kernel(converg, GRT_CONVERG_MASK_MODIFY_KERNEL, Kitv.k3[i], Kitv.F3[i], K->calc_upar, Kitv.Fz3[i]);
            }
            // 与原始核函数的采样顺序一致，右端点复用积分所用的值
            if(fstats != NULL && fstats[1] != NULL){
                for(int i = 0; i < 2; ++i){
                    KInterval *child = &children[i];
                    grt_converg_modify_kernel(converg, GRT_CONVERG_MASK_MODIFY_KERNEL, child->k3[1], child->F3[1], K->calc_upar, child->Fz3[1]);
                    grt_write_stats(fstats[1], child->k3[1], K->calc_upar ? child->Fz3[1] : child->F3[1]);
                    grt_write_stats(fstats[1], Kitv.k3[i+1], K->calc_upar ? Kitv.Fz3[i+1] : Kitv.F3[i+1]);
                }
            }
            accumulate_safim(&Kitv, dk0, nr, rs, K);
        }
    } // END sampling

    GRT_SAFE_FREE_PTR(stack.data);
    return kmax;
}
