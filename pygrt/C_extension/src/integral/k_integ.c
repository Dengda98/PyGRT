/**
 * @file   k_integ.c
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-04-03
 * 
 *     波数积分的公共状态、Bessel 系数和积分项组装
 *                   
 */


#include <stdio.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#include "grt/common/const.h"
#include "grt/common/bessel.h"
#include "grt/integral/k_integ.h"


K_INTEG * grt_init_K_INTEG(const bool calc_upar, const size_t nr)
{
    K_INTEG *K = GRT_SAFE_CALLOC(1, sizeof(K_INTEG));
    K->calc_upar = calc_upar;
    K->sumJ  = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
    K->sumJz = K->sumJr = NULL;
    if(calc_upar){
        K->sumJz = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
        K->sumJr = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
    }
    return K;
}

K_INTEG * grt_copy_K_INTEG(const K_INTEG *K, size_t nr)
{
    K_INTEG *K0 = GRT_SAFE_CALLOC(1, sizeof(K_INTEG));
    // 先直接赋值，实现浅拷贝
    *K0 = *K;

    // 对指针部分再重新申请内存并赋值，实现深拷贝
    K0->sumJ  = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
    memcpy(K0->sumJ, K->sumJ, sizeof(cplxIntegGrid)*nr);
    K0->sumJz = K0->sumJr = NULL;
    if(K->calc_upar){
        K0->sumJz = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
        memcpy(K0->sumJz, K->sumJz, sizeof(cplxIntegGrid)*nr);
        K0->sumJr = GRT_SAFE_CALLOC(nr, sizeof(cplxIntegGrid));
        memcpy(K0->sumJr, K->sumJr, sizeof(cplxIntegGrid)*nr);
    }
    return K0;
}

void grt_free_K_INTEG(K_INTEG *K)
{
    GRT_SAFE_FREE_PTR(K->sumJ);
    GRT_SAFE_FREE_PTR(K->sumJz);
    GRT_SAFE_FREE_PTR(K->sumJr);
    GRT_SAFE_FREE_PTR(K);
}


void grt_bessel_coef(real_t k, real_t r, bool calc_uir, GRT_BESSEL_COEF *coef)
{
    coef->moment_scale = k;
    real_t x = GRT_IS_ZERO(r) ? 0.0 : k*r;
    real_t *J = coef->J;
    grt_bessel012(x, &J[0], &J[1], &J[2]);

    // 小 x 时用递推式，包含 x=0 的极限；大 x 时直接相除以免相邻阶相消
    if(x < 1.0){
        coef->near_J[1] = (J[0] + J[2])/2.0;
        coef->near_J[2] = (J[1] + jn(3, x))/4.0;
    } else {
        coef->near_J[1] = J[1]/x;
        coef->near_J[2] = J[2]/x;
    }
    if(calc_uir){
        coef->Jr[0]      = -k*J[1];
        coef->Jr[1]      =  k*(J[0] - J[2])/2.0;
        coef->Jr[2]      =  k*(J[1] - 2.0*coef->near_J[2]);
        coef->near_Jr[1] = -k*coef->near_J[2];
        coef->near_Jr[2] = (x < 1.0) ? k*(J[0] - jn(4, x))/8.0 : k*(J[1] - 3.0*coef->near_J[2])/x;
    }
}


void grt_bessel_coef_dk(real_t k, real_t r, bool calc_uir, GRT_BESSEL_COEF *coef, GRT_BESSEL_COEF *deriv)
{
    // 由径向导数换算波数导数，位移本身也需要 Jr 和 near_Jr
    grt_bessel_coef(k, r, true, coef);
    real_t x = k*r;
    deriv->moment_scale = k;
    for(int m = 0; m <= GRT_MORDER_MAX; ++m){
        deriv->J[m] = (r/k)*coef->Jr[m];
        if(m > 0){
            deriv->near_J[m] = (r/k)*coef->near_Jr[m];
        }
    }
    if(calc_uir){
        // Bessel 方程给出 d[k*Jm'(x)]/dk = m^2*Jm(x)/x - x*Jm(x)
        // 对近场项 Bm = Jm(x)/x，利用 B1' = -B2 和 J2' = J1 - 2*B2，避免在 x=0 处相除
        deriv->Jr[0] = -x*coef->J[0];
        deriv->Jr[1] = coef->near_J[1] - x*coef->J[1];
        deriv->Jr[2] = 4.0*coef->near_J[2] - x*coef->J[2];
        deriv->near_Jr[1] = -coef->Jr[2]/k;
        deriv->near_Jr[2] = (coef->Jr[1] - 3.0*coef->near_Jr[2])/k;
    }
}


void grt_filon_coef(real_t k, real_t r, real_t wc, real_t ws, bool calc_uir, GRT_BESSEL_COEF *coef)
{
    real_t x = k*r;
    real_t phi = x - QUARTERPI;
    real_t c = cos(phi);
    real_t s = sin(phi);
    real_t scale = 1.0/sqrt(k);

    // 相邻阶的相位相差 PI/2，普通项和近场项共用同一组带权振幅
    coef->moment_scale = k;
    coef->J[0] = scale * (wc*c + ws*s);
    coef->J[1] = scale * (wc*s - ws*c);
    coef->J[2] = -coef->J[0];
    coef->near_J[1] = coef->J[1]/x;
    coef->near_J[2] = coef->J[2]/x;
    if(calc_uir){
        // 大 kr 时仅保留相位的径向导数，即 -k*J_{m+1}
        coef->Jr[0] = -k*coef->J[1];
        coef->Jr[1] =  k*coef->J[0];
        coef->Jr[2] = -coef->Jr[0];
        coef->near_Jr[1] = coef->Jr[1]/x;
        coef->near_Jr[2] = coef->Jr[2]/x;
    }
}


void grt_bessel_moments(real_t h, real_t r, real_t dk, GRT_BESSEL_COEF coef[5])
{
    real_t R = hypot(h, r);
    real_t a = h/R;
    real_t t = (r/R)/(1.0 + a);

    // M[p][m] = (-d/dh)^p (t^m/R)，由 R^2 M'' + 3h M' + (1-m^2) M = 0 递推
    // 近场项用 J_m(x)/x = (J_{m-1}+J_{m+1})/(2m)
    real_t M[5][5];
    real_t base = 1.0/(dk*R);
    for(int m = 0; m <= 4; ++m){
        M[0][m] = base;
        M[1][m] = (a + m)*base/R;
        for(int p = 1; p < 4; ++p){
            M[p+1][m] = ((2*p+1)*a*M[p][m] + (m*m - p*p)*M[p-1][m]/R)/R;
        }
        base *= t;
    }
    for(int p = 0; p <= 4; ++p){
        coef[p].moment_scale = 1.0;  // 积分矩已包含矩源的测度 k
        memcpy(coef[p].J, M[p], sizeof(coef[p].J));
        coef[p].near_J[1] = (M[p][0] + M[p][2])/2.0;
        coef[p].near_J[2] = (M[p][1] + M[p][3])/4.0;
    }
    for(int p = 0; p < 4; ++p){
        const real_t *J = M[p+1];
        coef[p].Jr[0]      = -J[1];
        coef[p].Jr[1]      = (J[0] - J[2])/2.0;
        coef[p].Jr[2]      = (J[1] - J[3])/2.0;
        coef[p].near_Jr[1] = -coef[p+1].near_J[2];
        coef[p].near_Jr[2] = (J[0] - J[4])/8.0;
    }
}


void grt_int_Pk_coef(const GRT_BESSEL_COEF *coef, const cplxChnlGrid QWV, bool calc_uir, cplxIntegGrid SUM)
{
    const real_t *J = calc_uir ? coef->Jr : coef->J;
    const real_t *near_J = calc_uir ? coef->near_Jr : coef->near_J;
    for(int i = 0; i < GRT_SRC_M_NUM; ++i){
        real_t scale = GRT_SRC_M_INDEX_IS_FORCE(i) ? 1.0 : coef->moment_scale;
        grt_int_Pk_row(GRT_SRC_M_ORDERS[i], J, near_J, QWV[i], scale, SUM[i]);
    }
}


void grt_merge_Pk(const cplxIntegGrid sumJ, cplxChnlGrid tol)
{   
    for(int i=0; i<GRT_SRC_M_NUM; ++i){
        int modr = GRT_SRC_M_ORDERS[i];
        if(modr==0){
            tol[i][0] = sumJ[i][2];
            tol[i][1] = sumJ[i][0];
        }
        else {
            tol[i][0] = sumJ[i][2];
            tol[i][1] = sumJ[i][0] + sumJ[i][1];
            tol[i][2] = - sumJ[i][1] + sumJ[i][3];
        }
    }
}
