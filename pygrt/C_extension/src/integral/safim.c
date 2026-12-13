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

#include "grt/integral/safim.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/iostats.h"
#include "grt/common/const.h"
#include "grt/common/model.h"


/**
 * 用于判断拟合情况，当|F(k)| < s * max{|F(k)|}，调整该区间的F(k)积分和，
 * 防止其在小幅值处采样过多。
 */
#define REF_AMP_SCALE 1e-6 

/**
 * 自适应划分区间的最小dk
 */
#define SA_MIN_DK 1e-7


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
    real_t k3[3];
    real_t sqrt_k[3];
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
 * 三点辛普森积分计算，基于区间内三个点的函数值，定义二次曲线，再根据stats定义积分区间,
 * 假设区间内三点为[a, a+h, a+2h]，stats的取值对应的积分区间为
 *    + stats = -1,  [a-2h, a]
 *    + stats = 1,   [a, a+2h]
 *    + stats = 2,   [a+2h, a+4h]
 *    + stats = 3,   [a, a+h]
 *    + stats = 4,   [a+h, a+2h]
 * 
 */
static cplx_t simpson(const KInterval *item_pt, int im, int iqwv, bool isuiz, SIMPSON_INTV stats) {
    cplx_t Fint = 0.0;
    real_t klen = item_pt->k3[2] -  item_pt->k3[0];
    const cplxChnlGrid *F3 = isuiz ? item_pt->Fz3 : item_pt->F3;
    
    const real_t *sk = item_pt->sqrt_k;
    cplx_t f0 = F3[0][im][iqwv]*sk[0];
    cplx_t f1 = F3[1][im][iqwv]*sk[1];
    cplx_t f2 = F3[2][im][iqwv]*sk[2];

    if(stats == SIMPSON_A_Ap2H){
        Fint = klen * (f0 + 4.0*f1 + f2) / 6.0;
    }
    else if(stats == SIMPSON_As2H_A){
        Fint = klen * (19.0*f0 - 20.0*f1 + 7.0*f2) / 6.0;
    }
    else if(stats == SIMPSON_Ap2H_Ap4H){
        Fint = klen * (7.0*f0 - 20.0*f1 + 19.0*f2) / 6.0;
    }
    else if(stats == SIMPSON_A_ApH){
        Fint = klen * (5.0*f0 + 8.0*f1 - f2) / 24.0;
    }
    else if(stats == SIMPSON_ApH_Ap2H){
        Fint = klen * ( - f0 + 8.0*f1 + 5.0*f2) / 24.0;
    }
    else{
        GRTRaiseError("wrong simpson stats (%d).\n", stats);
    }

    return Fint;
}

/** 比较QWV的最大绝对值 */
static void get_maxabsQWV(const cplxChnlGrid F, real_t maxabsF[GRT_GTYPES_MAX]){
    real_t tmp;
    GRT_LOOP_ChnlGrid(im, c){
        tmp = fabs(F[im][c]);
        if(tmp > maxabsF[GRT_SRC_M_GTYPES[im]]){
            maxabsF[GRT_SRC_M_GTYPES[im]] = tmp;
        }
    }
}


/** 检查区间是否符合要求，返回True表示通过 */
static bool check_fit(
    const KInterval *ptKitv, const KInterval *ptKitvL, const KInterval *ptKitvR, real_t kref,
    bool isuiz, const real_t maxabsQWV[GRT_GTYPES_MAX], real_t tol)
{
    // 计算积分差异
    cplx_t S11, S12, S21, S22;

    // 核函数
    const cplxChnlGrid *F3L = ptKitvL->F3;
    const cplxChnlGrid *F3R = ptKitvR->F3;
    if(isuiz){
        F3L = ptKitvL->Fz3;
        F3R = ptKitvR->Fz3;
    }

    // 低幅值时按 sqrt(k) 的积分缩放参考幅值
    real_t kcoef12 = RTWOTHIRD * (ptKitv->k3[1]*ptKitv->sqrt_k[1] - ptKitv->k3[0]*ptKitv->sqrt_k[0]);
    real_t kcoef23 = RTWOTHIRD * (ptKitv->k3[2]*ptKitv->sqrt_k[2] - ptKitv->k3[1]*ptKitv->sqrt_k[1]);
    real_t kcoef13 = kcoef12 + kcoef23;

    real_t S_dif, S_ref;
    bool badtol = false;

    GRT_LOOP_ChnlGrid(im, c){
        int igtyp = GRT_SRC_M_GTYPES[im];
        if(GRT_SRC_M_ORDERS[im]==0 && GRT_QWV_CODES[c]=='v'){
            continue;
        }

        // k值在后段，只根据数值稳定的v分量判断是否拟合好
        if((kref > 0.0) && (ptKitv->k3[0] > kref) && (GRT_QWV_CODES[c] != 'v')){
            continue;
        }

        S11 = simpson(ptKitv, im, c, isuiz, SIMPSON_A_ApH);
        S12 = simpson(ptKitv, im, c, isuiz, SIMPSON_ApH_Ap2H);
        S21 = simpson(ptKitvL, im, c, isuiz, SIMPSON_A_Ap2H);
        S22 = simpson(ptKitvR, im, c, isuiz, SIMPSON_A_Ap2H);

        real_t ref_amp = REF_AMP_SCALE*maxabsQWV[igtyp];
        // 左右子区间共用一个端点
        bool islowamp = fabs(F3L[0][im][c]) < ref_amp;
        for(int d = 1; d < 3; ++d){
            islowamp = islowamp && (fabs(F3L[d][im][c]) < ref_amp) && (fabs(F3R[d][im][c]) < ref_amp);
        }
        // 如果核函数幅值确实较低，则限制S_ref，此时正负号不重要
        // 三个拟合规则(a,b,c)
        // (a)
        if(islowamp){
            S_ref = ref_amp * kcoef13;
        } else {
            S_ref = fabs(S11 + S12 + S21 + S22);
        }
        S_dif = fabs(S11 + S12 - S21 - S22);
        badtol = badtol || (S_dif > tol*S_ref);  // 有一个不合格就继续采样
        if(badtol){
            goto BEFORE_RETURN;
        }
        // (b)
        if(islowamp){
            S_ref = ref_amp * kcoef12;
        } else {
            S_ref = fabs(S11 + S21);
        }
        S_dif = fabs(S11 - S21);
        badtol = badtol || (S_dif > tol*S_ref);  // 有一个不合格就继续采样
        if(badtol){
            goto BEFORE_RETURN;
        }
        // (c)
        if(islowamp){
            S_ref = ref_amp * kcoef23;
        } else {
            S_ref = fabs(S12 + S22);
        }
        S_dif = fabs(S12 - S22);
        badtol = badtol || (S_dif > tol*S_ref);  // 有一个不合格就继续采样
        if(badtol){
            goto BEFORE_RETURN;
        }
    }

    BEFORE_RETURN:
    return (! badtol);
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
static void interv_integ(const KInterval *itv, real_t dk0, size_t nr, const real_t *rs, K_INTEG *K)
{
    for(size_t ir = 0; ir < nr; ++ir){
        real_t r = rs[ir];
        real_t scale = sqrt(2.0/(PI*r)) / dk0;
        grt_int_Pk_sa_filon(itv->k3, r, itv->F3, false, K->SUM);
        GRT_LOOP_IntegGrid(im, v){
            K->sumJ[ir][im][v] += scale * K->SUM[im][v];
        }
        if(K->calc_upar){
            grt_int_Pk_sa_filon(itv->k3, r, itv->Fz3, false, K->SUM);
            GRT_LOOP_IntegGrid(im, v){
                K->sumJz[ir][im][v] += scale * K->SUM[im][v];
            }
            grt_int_Pk_sa_filon(itv->k3, r, itv->F3, true, K->SUM);
            GRT_LOOP_IntegGrid(im, v){
                K->sumJr[ir][im][v] += scale * K->SUM[im][v];
            }
        }
    }
}


real_t grt_sa_filon_integ(
    MODEL1D_STATE *mstat, real_t k0, real_t dk0, real_t tol, real_t kmax, real_t kref,
    size_t nr, real_t *rs, K_INTEG *K, FILE *fstats[2], GRT_KernelFunc kerfunc)
{   
    
    if(k0 >= kmax){
        return k0;
    }

    // 从震源层到接收层存在液层时，SH 波无法传播，所有波数都要检查 P-SV 分量
    if(kref > 0.0){
        const MODEL1D *m = mstat->mod1d;
        for(size_t i = GRT_MIN(m->isrc, m->ircv); i <= GRT_MAX(m->isrc, m->ircv); ++i){
            if(m->isLiquid[i]){
                kref = 0.0;
                break;
            }
        }
    }

    // 区间栈
    KIntervalStack stack;
    stack_init(&stack, 64);

    // 初始化一个总区间
    KInterval Kitv = {.k3 = {k0, (k0 + kmax)*0.5, kmax}};
    // 自适应判据使用未扣除 DCM 的核，复用 DWM 末点及 DCM 上限
    memcpy(Kitv.F3[0], K->QWV_raw, sizeof(cplxChnlGrid));
    if(K->calc_upar){
        memcpy(Kitv.Fz3[0], K->QWVz_raw, sizeof(cplxChnlGrid));
    }
    if(K->applyDCM){
        memcpy(Kitv.F3[2], K->QWV_kmax, sizeof(cplxChnlGrid));
        if(K->calc_upar){
            memcpy(Kitv.Fz3[2], K->QWVz_kmax, sizeof(cplxChnlGrid));
        }
    }
    int end = K->applyDCM ? 2 : 3;
    for(int i = 1; i < end; ++i){
        kerfunc(mstat, Kitv.k3[i], Kitv.F3[i], K->calc_upar, Kitv.Fz3[i]);
        if(mstat->stats == GRT_INVERSE_FAILURE){
            goto BEFORE_RETURN;
        }
    }

    // 每个新采样点只更新一次幅值上限，力源和矩源分别统计
    real_t maxabsQWV[GRT_GTYPES_MAX] = {0};
    real_t maxabsQWV_uiz[GRT_GTYPES_MAX] = {0};
    for(int i = 0; i < 3; ++i){
        Kitv.sqrt_k[i] = sqrt(Kitv.k3[i]);
        get_maxabsQWV(Kitv.F3[i], maxabsQWV);
        if(K->calc_upar){
            get_maxabsQWV(Kitv.Fz3[i], maxabsQWV_uiz);
        }
    }
    stack_push(&stack, Kitv);

    // PTAM 续积分需要右端点，DCM 则保留扣除后的左端点
    if(!K->applyDCM){
        memcpy(K->QWV, Kitv.F3[2], sizeof(cplxChnlGrid));
        if(K->calc_upar){
            memcpy(K->QWVz, Kitv.Fz3[2], sizeof(cplxChnlGrid));
        }
    }

    // 始终使用原核函数进行自适应采样
    while(stack.size > 0) {
        Kitv = stack_pop(&stack);

        // 子区间复用父区间的端点和中点，仅计算两个新的中点
        KInterval children[2] = {0};
        for(int i = 0; i < 2; ++i){
            KInterval *child = &children[i];
            child->k3[0] = Kitv.k3[i];
            child->k3[1] = (Kitv.k3[i] + Kitv.k3[i+1])*0.5;
            child->k3[2] = Kitv.k3[i+1];
            child->sqrt_k[0] = Kitv.sqrt_k[i];
            child->sqrt_k[1] = sqrt(child->k3[1]);
            child->sqrt_k[2] = Kitv.sqrt_k[i+1];
            memcpy(child->F3[0], Kitv.F3[i], sizeof(cplxChnlGrid));
            memcpy(child->F3[2], Kitv.F3[i+1], sizeof(cplxChnlGrid));
            if(K->calc_upar){
                memcpy(child->Fz3[0], Kitv.Fz3[i], sizeof(cplxChnlGrid));
                memcpy(child->Fz3[2], Kitv.Fz3[i+1], sizeof(cplxChnlGrid));
            }
            kerfunc(mstat, child->k3[1], child->F3[1], K->calc_upar, child->Fz3[1]);
            if(mstat->stats == GRT_INVERSE_FAILURE){
                goto BEFORE_RETURN;
            }
            get_maxabsQWV(child->F3[1], maxabsQWV);
            if(K->calc_upar){
                get_maxabsQWV(child->Fz3[1], maxabsQWV_uiz);
            }
        }

        // 使用普通核函数判断是否继续细分，近场项沿用相同分段进行积分
        bool goodtol = check_fit(&Kitv, &children[0], &children[1], kref, false, maxabsQWV, tol);
        if(K->calc_upar){
            goodtol = goodtol && check_fit(&Kitv, &children[0], &children[1], kref, true, maxabsQWV_uiz, tol);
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
            // 区间已经确定，扣除 DCM 提取项后再累加积分
            if(K->applyDCM){
                for(int i = 0; i < 3; ++i){
                    if(Kitv.k3[i] == k0){
                        memcpy(Kitv.F3[i], K->QWV, sizeof(cplxChnlGrid));
                        if(K->calc_upar){
                            memcpy(Kitv.Fz3[i], K->QWVz, sizeof(cplxChnlGrid));
                        }
                        continue;
                    }
                    grt_int_dcm_revision(kmax, Kitv.k3[i], Kitv.F3[i], K->QWV_kmax, K->calc_upar, Kitv.Fz3[i], K->QWVz_kmax);
                }
                // 仅在需要输出时改造拟合检查用的子区间中点
                if(fstats != NULL && fstats[1] != NULL){
                    for(int i = 0; i < 2; ++i){
                        KInterval *child = &children[i];
                        grt_int_dcm_revision(kmax, child->k3[1], child->F3[1], K->QWV_kmax, K->calc_upar, child->Fz3[1], K->QWVz_kmax);
                    }
                }
            }
            // 与原始核函数的采样顺序一致，右端点复用积分所用的值
            if(fstats != NULL && fstats[1] != NULL){
                for(int i = 0; i < 2; ++i){
                    const KInterval *child = &children[i];
                    grt_write_stats(fstats[1], child->k3[1], K->calc_upar ? child->Fz3[1] : child->F3[1]);
                    grt_write_stats(fstats[1], Kitv.k3[i+1], K->calc_upar ? Kitv.Fz3[i+1] : Kitv.F3[i+1]);
                }
            }
            interv_integ(&Kitv, dk0, nr, rs, K);
        }
    } // END sampling

    BEFORE_RETURN:
    GRT_SAFE_FREE_PTR(stack.data);
    return Kitv.k3[2];
}
