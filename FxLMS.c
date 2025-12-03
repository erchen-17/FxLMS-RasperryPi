#include "FxLMS.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
/* ===================== 主通路 FxLMS（固定 Ŝ）实现 ===================== */

static FXLMS_State g_fx = {0};

int fxlms_init(double step_size, uint32_t num_taps)
{
    if (num_taps == 0) return -1;

    fxlms_free();
    g_fx.M   = num_taps;
    g_fx.mu  = step_size;
    g_fx.eps = 1e-12;

    g_fx.w     = (double*)calloc(num_taps, sizeof(double));
    g_fx.xbuf  = (double*)calloc(num_taps, sizeof(double));
    g_fx.xfbuf = (double*)calloc(num_taps, sizeof(double));
    g_fx.Szh     = (double*)calloc(num_taps, sizeof(double));
    if (!g_fx.w || !g_fx.xbuf || !g_fx.xfbuf || !g_fx.Szh) {
        fxlms_free();
        return -2;
    }
    /* 全 0 初值即可 */
    return 0;
}

int fxlms_set_secondary(const double* S_hat, uint32_t num_taps)
{
    if (!S_hat || num_taps == 0) return -1;
    if (!g_fx.Szh || g_fx.M != num_taps) return -2;

    memcpy(g_fx.Szh, S_hat, num_taps * sizeof(double));

    /* 如果尚未单独设置 S_err，就让它默认指向 Szh */
    if (!g_fx.S_err)
        g_fx.S_err = g_fx.Szh;

    return 0;
}

void fxlms_compute_output(double x_sample, double *u_out)
{
    if (!u_out || !g_fx.w || !g_fx.xbuf || g_fx.M == 0) {
        if (u_out) *u_out = 0.0;
        return;
    }

    const uint32_t M = g_fx.M;

    if (M > 1) {
        double *dst = g_fx.xbuf + (M - 1);  // 指向最后一个元素
        double *src = dst - 1;              // 指向倒数第二个元素
        uint32_t k = M - 1;
        while (k--) {
            *dst-- = *src--;
        }
    }
    g_fx.xbuf[0] = x_sample;

    // 2) 计算输出 u(n) = w^T x，用指针做点积
    double u = 0.0;
    double *pw  = g_fx.w;
    double *px  = g_fx.xbuf;
    double *end = g_fx.w + M;

    while (pw < end) {
        u += (*pw++) * (*px++);
    }

    *u_out = u;
}

// 只更新权重,不计算输出
void fxlms_update_weights(double e_sample)
{
    if (!g_fx.w || !g_fx.xbuf || !g_fx.xfbuf || !g_fx.Szh || g_fx.M == 0) {
        return;
    }

    const uint32_t M = g_fx.M;

    /* 1) 计算 filtered-x: x_f(n) = (Ŝ * x)(n)  -> 点积 Szh · xbuf */
    double x_f = 0.0;
    double *pS   = g_fx.Szh;
    double *px   = g_fx.xbuf;
    double *pend = g_fx.Szh + M;

    while (pS < pend) {
        x_f += (*pS++) * (*px++);
    }

    if (M > 1) {
        double *dst = g_fx.xfbuf + (M - 1); // 指向最后一个元素
        double *src = dst - 1;              // 指向倒数第二个
        uint32_t k = M - 1;
        while (k--) {
            *dst-- = *src--;
        }
    }
    g_fx.xfbuf[0] = x_f;

    /* 3) 计算功率（可选 NLMS） */
    double power = 1.0;
    if (USE_NLMS) {
        power = 0.0;
        double *pxf  = g_fx.xfbuf;
        pend         = g_fx.xfbuf + M;
        while (pxf < pend) {
            double v = *pxf++;
            power += v * v;
        }
        if (power < 1e-12) {
            power = 1e-12;
        }
    }

    /* 4) 更新权重：w[i] += mu * e * x_f(i) / power (NLMS) 或 w[i] += mu * e * x_f(i) (LMS) */
    double scale = g_fx.mu * e_sample / power;   // USE_NLMS=0 时 power=1，相当于普通 LMS

    double *pw   = g_fx.w;
    double *pxf2 = g_fx.xfbuf;
    pend         = g_fx.w + M;

    while (pw < pend) {
        *pw++ += scale * (*pxf2++);
    }
}

size_t fxlms_copy_weights(double* out_w, size_t max_len)
{
    if (!out_w || max_len == 0 || g_fx.M == 0 || !g_fx.w) return 0;
    const size_t n = (max_len < g_fx.M) ? max_len : g_fx.M;
    memcpy(out_w, g_fx.w, n * sizeof(double));
    return n;
}

void fxlms_free(void)
{
    free(g_fx.w);     g_fx.w = NULL;
    free(g_fx.xbuf);  g_fx.xbuf = NULL;
    free(g_fx.xfbuf); g_fx.xfbuf = NULL;
    free(g_fx.Szh);     g_fx.Szh = NULL;
    memset(&g_fx, 0, sizeof(g_fx));
}


/* ===================== 次级路径估计：保留你的代码与辅助接口 ===================== */

int fxlms_sec_init(FXLMS_State* st, int M, double mu)
{
    if (!st || M <= 0) return -1;

    memset(st, 0, sizeof(*st));

    st->M  = M;
    st->mu = mu;

    /* 主 Szh */
    st->Szh = (double*)calloc((size_t)M, sizeof(double));
    if (!st->Szh) {
        fxlms_sec_free(st);
        return -2;
    }

    /* FFT 相关缓冲区 */
    st->Szh_fft_re = (double*)calloc((size_t)M, sizeof(double));
    st->Szh_fft_im = (double*)calloc((size_t)M, sizeof(double));
    st->absS       = (double*)calloc((size_t)M, sizeof(double));
    st->invS_re    = (double*)calloc((size_t)M, sizeof(double));
    st->invS_im    = (double*)calloc((size_t)M, sizeof(double));
    st->ifft_re    = (double*)calloc((size_t)M, sizeof(double));
    st->ifft_im    = (double*)calloc((size_t)M, sizeof(double));

    if (!st->Szh_fft_re || !st->Szh_fft_im || !st->absS ||
        !st->invS_re || !st->invS_im || !st->ifft_re || !st->ifft_im)
    {
        fxlms_sec_free(st);
        return -3;
    }

    return 0;
}


void fxlms_sec_free(FXLMS_State* st)
{
    if (!st) return;

    /* 主 Szh */
    free(st->Szh);
    st->Szh = NULL;

    /* FFT 缓冲区 */
    free(st->Szh_fft_re);
    st->Szh_fft_re = NULL;

    free(st->Szh_fft_im);
    st->Szh_fft_im = NULL;

    free(st->absS);
    st->absS = NULL;

    free(st->invS_re);
    st->invS_re = NULL;

    free(st->invS_im);
    st->invS_im = NULL;

    free(st->ifft_re);
    st->ifft_re = NULL;

    free(st->ifft_im);
    st->ifft_im = NULL;

    /* 参数 */
    st->M  = 0;
    st->mu = 0.0;
}


static void dft_real(const double *in_re,
                     double *out_re, double *out_im,
                     int M)
{
    const double TWO_PI = 6.28318530717958647692;
    for (int k = 0; k < M; ++k) {
        double sum_re = 0.0;
        double sum_im = 0.0;
        for (int n = 0; n < M; ++n) {
            double angle = -TWO_PI * k * n / (double)M;
            double c = cos(angle);
            double s = sin(angle);
            sum_re += in_re[n] * c;
            sum_im += in_re[n] * s;
        }
        out_re[k] = sum_re;
        out_im[k] = sum_im;
    }
}


static void idft(const double *in_re, const double *in_im,
                 double *out_re, double *out_im,
                 int M)
{
    const double TWO_PI = 6.28318530717958647692;
    for (int n = 0; n < M; ++n) {
        double sum_re = 0.0;
        double sum_im = 0.0;
        for (int k = 0; k < M; ++k) {
            double angle = TWO_PI * k * n / (double)M;
            double c = cos(angle);
            double s = sin(angle);

            /* (a+jb)*(c+js) = (ac - bs) + j(as + bc) */
            double a = in_re[k];
            double b = in_im[k];
            double re = a * c - b * s;
            double im = a * s + b * c;

            sum_re += re;
            sum_im += im;
        }
        out_re[n] = sum_re / (double)M;
        out_im[n] = sum_im / (double)M;
    }
}

void FxNLMS_updateSecondary(FXLMS_State *st,
                            const double *x_norm, /* 对应 MATLAB 的 x_norm */
                            const double *yp,
                            int N)
{
    int    M     = (int)st->M;
    double mu_sp = st->mu;

    /* ---------------------------
     * 1. 时域 NLMS 更新 Szh
     * --------------------------*/
    for (int n = M - 1; n < N; ++n) {
        double dot = 0.0;

        /* yvec = x_norm(n:-1:n-M+1) */
        for (int i = 0; i < M; ++i) {
            int idx = n - i;             /* 对应 MATLAB 的 n-i */
            dot += st->Szh[i] * x_norm[idx];
        }

        double e_hat = yp[n] - dot;

        /* Szh = Szh + mu_sp * yvec * e_hat */
        for (int i = 0; i < M; ++i) {
            int idx = n - i;
            st->Szh[i] += mu_sp * x_norm[idx] * e_hat;
        }
    }
    if (USE_FFT_FOR_SZH)
    {
        double *Szh_fft_re = st->Szh_fft_re;
        double *Szh_fft_im = st->Szh_fft_im;
        double *absS       = st->absS;
        double *invS_re    = st->invS_re;
        double *invS_im    = st->invS_im;
        double *ifft_re    = st->ifft_re;
        double *ifft_im    = st->ifft_im;

        /* 1) FFT: Szh_fft = fft(Szh) */
        dft_real(st->Szh, Szh_fft_re, Szh_fft_im, M);

        /* 2) absS = abs(Szh_fft); absS(k) = max(absS(k), eps) */
        for (int k = 0; k < M; ++k) {
            double mag = sqrt(Szh_fft_re[k] * Szh_fft_re[k] +
                              Szh_fft_im[k] * Szh_fft_im[k]);

            /* 使用 st->eps，如果没设置则退回一个安全下界 */
            double e = (st->eps > 0.0) ? st->eps : 1e-12;
            if (mag < e) {
                mag = e;
            }
            absS[k] = mag;
        }

        /* 3) invS = 1 ./ absS; 纯实数谱 */
        for (int k = 0; k < M; ++k) {
            invS_re[k] = 1.0 / absS[k];
            invS_im[k] = 0.0;
        }

        /* 4) Szh = abs(ifft(invS)) */
        idft(invS_re, invS_im, ifft_re, ifft_im, M);

        for (int k = 0; k < M; ++k) {
            st->Szh[k] = fabs(ifft_re[M - k - 1]);
        }
    }
}
