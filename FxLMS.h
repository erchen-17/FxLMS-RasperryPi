#pragma once
#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define USE_FFT_FOR_SZH 0
#define USE_NLMS 1
/* 与嵌入式代码一致的别名 */
typedef float float32_t;

/* ================== 主通路 FxLMS（运行期固定使用已估计 Ŝ） ================== */

/**
 * 初始化 FxLMS 主滤波器（仅分配/清零权值与缓冲，不设置 Ŝ）。
 * @param step_size   NLMS 步长（如 1e-3 ~ 1e-2 视能量而定）
 * @param num_taps    抽头数 M
 * @return 0 成功，非 0 失败
 */
int fxlms_init(double step_size, uint32_t num_taps);

/**
 * 设置/冻结次级路径 Ŝ（运行期只读）。长度必须等于 init 时的 M。
 * 可在用你的估计函数得到 Ŝ 之后调用一次。
 */
int fxlms_set_secondary(const double* S_hat, uint32_t num_taps);

/**
 * 逐样本处理：输入参考 x(n) 与误差/期望 d(n)，输出 y(n) 送扬声器。
 * 若 e_out 非空，写入 e(n) = d(n) - y(n)。
 * 算法：y = w^T x；x_f = Ŝ * x；w <- w + mu * e * x_f / (eps + ||x_f||^2)
 */
double fxlms_process_sample(double x_sample,
                               double d_sample,
                               double* e_out);

/** 可选：导出当前权值 */
size_t fxlms_copy_weights(double* out_w, size_t max_len);

/** 释放资源 */
void fxlms_free(void);


/* ================== 你的“次级路径估计”接口（保留可用） ================== */

typedef struct {
    double* w;      // 以[w_0(n), w_1(n)形式存在]
    double* xbuf;   /* 参考状态（最新样本在 xbuf[0]）[M] */
    double* xfbuf;  /* filtered-x 的状态 [M] */
    double* Szh;    /* 冻结的次级路径 Ŝ [M] */
    uint32_t M;     /* 抽头数 */
    double   mu;    /* 步长（这里也作为 mu_sp 使用） */
    double   eps;   /* 归一化防零，也用于频域防零 */

    double* S_err;

    /* —— 新增：FFT 后处理用的工作缓冲，每个长度=M —— */
    double* Szh_fft_re;  /* [M] */
    double* Szh_fft_im;  /* [M] */
    double* absS;        /* [M] */
    double* invS_re;     /* [M] */
    double* invS_im;     /* [M] */
    double* ifft_re;     /* [M] */
    double* ifft_im;     /* [M] */
} FXLMS_State;


/** 为 Ŝ 估计分配/释放内存（与下面的更新函数配套） */
int  fxlms_sec_init(FXLMS_State* st, int M, double mu);
void fxlms_sec_free(FXLMS_State* st);

/* 新接口：输入参考 x(n) 与误差 e(n)，输出反噪 u(n) */
void fxlms_update_weights(double e_sample);

/**
 * 你的原函数（保留原型）：用一段 x 和 yp 估计次级路径 Ŝ，写入 st->Szh。
 * 无 NUPDATE、无 Szh_reversed。
 */
void FxNLMS_updateSecondary(FXLMS_State *st, const double *x, const double *yp, int N);
void fxlms_compute_output(double x_sample, double *u_out);
#ifdef __cplusplus
}
#endif
