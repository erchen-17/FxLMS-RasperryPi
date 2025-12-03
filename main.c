//main.c

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include <signal.h>
#include <portaudio.h>

#include "audio_io.h"
#include "FxLMS.h"  /* fxlms_init / fxlms_set_secondary / fxlms_process_sample / FxNLMS_updateSecondary */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define USE_REALTIME_ANC 0

/* ==== 参数与尺寸 ==== */
#define M       128        /* 滤波器阶数 */

// 仿真参数
#define K       6          /* mu 的个数 */
#define NLEN    16000      /* 随机输入长度 */
#define TRIALS  100         /* 随机试验次数 */
#define N       NLEN
#define L       (N + M - 1)

//实际处理参数
#define SAMPLE_RATE 8000
#define FRAME_SIZE   64

static inline void conv1d(const double *h, int Mlen,
                          const double *x, int Nlen,
                          double *y)
{
    for (int n = 0; n < (Nlen + Mlen - 1); ++n) {
        double sum = 0.0;
        for (int k = 0; k < Mlen; ++k) {
            int j = n - k;
            if (j >= 0 && j < Nlen) sum += h[k] * x[j];
        }
        y[n] = sum;
    }
}

static double randu(void)
{
    return (rand() + 1.0) / (RAND_MAX + 2.0);
}


/* ----------- 生成 N(0,1) 的高斯随机数（缓存版 Box–Muller） ----------- */
static double randn_box_muller(void) {
    double u1 = randu();
    double u2 = randu();
    double r = sqrt(-2.0 * log(u1));
    double theta = 2.0 * M_PI * u2;
    return r * cos(theta);
}

// 简单示例：指数衰减型 FIR
void init_paths(double *Pz, double *Sz) {
    int delayP = 8;   // 主通道延迟
    int delayS = 5;   // 次通道延迟
    double alphaP = 0.9;
    double alphaS = 0.8;

    for (int i = 0; i < M; ++i) {
        Pz[i] = 0.0;
        Sz[i] = 0.0;
    }

    // 主通道：delta 延迟后加一个衰减尾巴
    for (int n = 0; n < M - delayP; ++n) {
        Pz[delayP + n] = pow(alphaP, n);
    }

    // 次通道：不同的延迟和衰减系数，避免和 P(z) 完全相似
    for (int n = 0; n < M - delayS; ++n) {
        Sz[delayS + n] = 0.8 * pow(alphaS, n);  // 0.8 是整体增益
    }
}

typedef struct {
    double *w;      /* 次级路径估计 (M tap) */
    double *u_buf;  /* 激励信号缓冲区 */
    int idx;
    double mu;
} SPState;


static int secondaryPathCallback(const void *input,
                                 void *output,
                                 unsigned long framesPerBuffer,
                                 const PaStreamCallbackTimeInfo *timeInfo,
                                 PaStreamCallbackFlags flags,
                                 void *userData)
{
    (void) timeInfo;
    (void) flags;

    SPState *st = (SPState *)userData;

    const float *in  = (const float *)input;
    float       *out = (float *)output;

    for (unsigned long n = 0; n < framesPerBuffer; n++)
    {
        /* --- 1) 激励信号 (白噪声) --- */
        double u = ((double)rand() / RAND_MAX) * 2.0 - 1.0;
        out[n] = (float)u;

        /* 保存到环形缓冲区 */
        st->u_buf[st->idx] = u;
        int k = st->idx;

        /* --- 2) 误差麦 --- */
        double e = in ? (double)in[n] : 0.0;

        /* --- 3) NLMS 收敛 --- */
        double y_hat = 0.0;
        double norm = 1e-6;

        /* 计算 y_hat = u_buf * w */
        for (int m = 0; m < M; m++) {
            y_hat += st->u_buf[k] * st->w[m];
            norm  += st->u_buf[k] * st->u_buf[k];

            k++;
            if (k >= M) k = 0;
        }

        double err = e - y_hat;
        double beta = st->mu / norm;

        /* 更新 w */
        k = st->idx;
        for (int m = 0; m < M; m++) {
            st->w[m] += beta * err * st->u_buf[k];
            k++;
            if (k >= M) k = 0;
        }

        /* idx 向后移动 */
        st->idx--;
        if (st->idx < 0) st->idx = M - 1;
    }

    return paContinue;
}

int estimate_secondary_path(double *S_hat, double mu, double duration_sec)
{
    printf("=== Secondary Path Identification ===\n");

    PaError err = Pa_Initialize();
    if (err != paNoError) {
        fprintf(stderr, "PortAudio init error: %s\n", Pa_GetErrorText(err));
        return -1;
    }

    /* --- 状态结构体 --- */
    SPState st;
    st.mu  = mu;
    st.idx = 0;

    st.w     = (double *)calloc(M, sizeof(double));
    st.u_buf = (double *)calloc(M, sizeof(double));

    if (!st.w || !st.u_buf) {
        fprintf(stderr, "Memory alloc failed\n");
        return -1;
    }

    /* --- I/O 参数：1 输入（误差麦），1 输出（噪声） --- */
    AudioIO_Params io = {
        .sampleRate      = SAMPLE_RATE,
        .framesPerBuffer = FRAME_SIZE,
        .inputChannels   = 1,
        .outputChannels  = 1,
        .inputDevice     = -1,
        .outputDevice    = -1
    };

    PaStreamParameters inputParams, outputParams;

    int inDev  = (io.inputDevice  < 0) ? Pa_GetDefaultInputDevice()  : io.inputDevice;
    int outDev = (io.outputDevice < 0) ? Pa_GetDefaultOutputDevice() : io.outputDevice;

    inputParams.device = inDev;
    inputParams.channelCount = 1;
    inputParams.sampleFormat = paFloat32;
    inputParams.suggestedLatency = Pa_GetDeviceInfo(inDev)->defaultLowInputLatency;
    inputParams.hostApiSpecificStreamInfo = NULL;

    outputParams.device = outDev;
    outputParams.channelCount = 1;
    outputParams.sampleFormat = paFloat32;
    outputParams.suggestedLatency = Pa_GetDeviceInfo(outDev)->defaultLowOutputLatency;
    outputParams.hostApiSpecificStreamInfo = NULL;

    PaStream *stream;

    /* --- 打开流 --- */
    err = Pa_OpenStream(&stream,
                        &inputParams,
                        &outputParams,
                        io.sampleRate,
                        io.framesPerBuffer,
                        paClipOff,
                        secondaryPathCallback,
                        &st);

    if (err != paNoError) {
        fprintf(stderr, "Stream open error: %s\n", Pa_GetErrorText(err));
        return -1;
    }

    /* --- 运行校准 --- */
    Pa_StartStream(stream);

    long total_ms = (long)(duration_sec * 1000);
    for (long t = 0; t < total_ms; t += 50)
        Pa_Sleep(50);

    Pa_StopStream(stream);
    Pa_CloseStream(stream);
    Pa_Terminate();

    /* --- 输出 S_hat --- */
    for (int i = 0; i < M; i++)
        S_hat[i] = st.w[i];

    free(st.w);
    free(st.u_buf);

    printf("Secondary path identification completed.\n");
    return 0;
}


static volatile int keepRunning = 1;

static int paCallback(const void *inputBuffer,
                      void *outputBuffer,
                      unsigned long framesPerBuffer,
                      const PaStreamCallbackTimeInfo *timeInfo,
                      PaStreamCallbackFlags statusFlags,
                      void *userData)
{
    (void)timeInfo;
    (void)statusFlags;
    (void)userData;

    const float *in  = (const float *)inputBuffer;
    float       *out = (float *)outputBuffer;

    if (!in || !out)
        return paContinue;

    /* 
       输入通道布局（float interleaved）：
       in[2*n + 0] = 参考麦 x(n)
       in[2*n + 1] = 误差麦 e(n)

       输出通道布局：
       out[n] = 控制信号 u(n)
    */

    for (unsigned long n = 0; n < framesPerBuffer; ++n)
    {
        float x = in[2*n + 0];   /* 参考信号 */
        float e = in[2*n + 1];   /* 误差信号 */

        float u = 0.0f;

        /* === 1) 计算控制输出 u(n) === */
        fxlms_compute_output((double)x, (double *)&u);

        /* === 2) 写到输出缓冲（扬声器） === */
        out[n] = u;

        /* === 3) 用误差麦克风更新权重 === */
        fxlms_update_weights((double)e);
    }

    return paContinue;
}


/* Ctrl+C 安全退出 */
static void intHandler(int sig) {
    keepRunning = 0;
}

int Simulation(void)
{
    /* 多组步长（可按需修改） */
    double mus[K] = {0.00001,  0.0001, 0.001, 0.01, 0.02, 0.03};

    /* 真实（或设定）的主/次级通道脉冲响应 */
    static double Pz[M];
    static double Sz[M];
    init_paths(Pz, Sz);
    
    printf("== FxLMS stream (fixed S_hat) ==\n");
    printf("N = %d, M = %d, K = %d, TRIALS = %d\n", N, M, K, TRIALS);

    /* 预分配缓存 */
    static double x[N];
    static double d_full[N];
    static double yp_short[N];
    static double d_long[L];
    static double yp_long[L];

    static double eall_sum[K * N];
    static double eall_avg[K * N];

    static double u_buffer[M];

    for (int j = 0; j < K * N; ++j) eall_sum[j] = 0.0;

    srand((unsigned)time(NULL));
    clock_t t0 = clock();

    for (int t = 0; t < TRIALS; ++t) {
        for (int j = 0; j < M; ++j) u_buffer[j] = 0.0;

        /* --- 1) 生成随机 x 并归一化到 |x|max = 1 --- */
        double maxx = 0.0;
        for (int n = 0; n < N; ++n) {
            x[n] = randn_box_muller();
            double ax = fabs(x[n]);
            if (ax > maxx) maxx = ax;
        }

        if (maxx > 0.0) {
            for (int n = 0; n < N; ++n) {
                x[n] /= maxx;
            }
        }

        /* --- 2) 合成 d = Pz * x, yp = Sz * x --- */
        conv1d(Pz, M, x, N, d_long);
        conv1d(Sz, M, x, N, yp_long);
        for (int n = 0; n < N; ++n) {
            d_full[n]   = d_long[n];
            yp_short[n] = yp_long[n];
        }

        /* --- 3) 估计一次次级路径 Ŝ，并冻结（运行期不再改变） --- */
        FXLMS_State sp_est;
        if (fxlms_sec_init(&sp_est, M, 0.01) != 0) {
            fprintf(stderr, "fxlms_sec_init failed\n");
            return 1;
        }
        FxNLMS_updateSecondary(&sp_est, x, yp_short, N);

        /* 将 Ŝ 设置到主通路 */
        double S_hat[M];
        //for (int i = 0; i < M; ++i) S_hat[i] = sp_est.Szh[i];
        for (int i = 0; i < M; ++i) S_hat[i] = sp_est.Szh[i];

        int idx = 0;
        /* --- 4) 对每个 mu，逐样本（FxLMS 经典流程）生成 u→过 S 得到 y_hat→算 e --- */
        for (int jm = 0; jm < K; ++jm) {

            if (fxlms_init(mus[jm], (uint32_t)M) != 0) {
                fprintf(stderr, "fxlms_init failed (mu=%g)\n", mus[jm]);
                fxlms_sec_free(&sp_est);
                return 1;
            }
            /* S_hat 仅用于 filtered-x（梯度估计） */
            if (fxlms_set_secondary(S_hat, (uint32_t)M) != 0) {
                fprintf(stderr, "fxlms_set_secondary failed\n");
                fxlms_free();
                fxlms_sec_free(&sp_est);
                return 1;
            }

            double *row_sum = &eall_sum[jm * N];
            
            // 清空u_buffer
            for (int j = 0; j < M; ++j) u_buffer[j] = 0.0;
            
            for (int n = 0; n < N; ++n) {
                // === 正确的因果顺序 ===
                
                // 1) 用当前权重 w(n) 和输入 x(n) 产生控制信号 u(n)
                double u = 0.0;
                fxlms_compute_output(x[n], &u);
                
                idx = (idx - 1 + M) % M;  // 往后“走一格”
                u_buffer[idx] = u;
                
                double y_hat = 0.0;
                int k = idx;
                for (int temp = 0; temp < M; ++temp) {
                    y_hat += u_buffer[k] * Sz[temp];
                    if (++k == M) k = 0;
                }
                
                // 3) 计算误差 e(n) = d(n) - y(n)
                double e = d_full[n] - y_hat;
                row_sum[n] += fabs(e);
                
                // 4) 用 e(n) 更新权重 w(n) -> w(n+1)
                fxlms_update_weights(e);
                
                // 下一次循环: w(n+1) 和 x(n+1) 会产生 u(n+1)
            }
            
            fxlms_free();
        }
        fxlms_sec_free(&sp_est);

        if (((t + 1) % 10) == 0 || (t + 1) == TRIALS) {
            printf("  - completed %d/%d trials\n", t + 1, TRIALS);
            fflush(stdout);
        }
    }

    /* 5) 取平均并输出文件 */
    for (int j = 0; j < K * N; ++j) eall_avg[j] = eall_sum[j] / (double)TRIALS;

    FILE *fp = fopen("eall_avg.txt", "w");
    if (fp) {
        setvbuf(fp, NULL, _IOFBF, 1 << 20);
        for (int jm = 0; jm < K; ++jm) {
            const double *row = &eall_avg[jm * N];
            for (int n = 0; n < N; ++n) {
                fprintf(fp, "%.10e", row[n]);
                if (n < N - 1) fputc(' ', fp);
            }
            fputc('\n', fp);
        }
        fclose(fp);
        printf("have written into eall_avg.txt\n");
    } else {
        fprintf(stderr, "can't open eall_avg.txt\n");
    }

    clock_t t1 = clock();
    printf("FxLMS stream total time: %.6f seconds\n", (double)(t1 - t0) / CLOCKS_PER_SEC);
    return 0;
}


int main(void)
{
    if (USE_REALTIME_ANC)
    {
        printf("==== Realtime FxNLMS ANC ====\n");
        signal(SIGINT, intHandler); //用于安全退出

        double mu = 0.3;

        /* ========== 1) 次级路径识别（先校准 S_hat） ========== */
        static double S_hat[M];

        printf("Estimating secondary path...\n");
        if (estimate_secondary_path(S_hat, 0.05, 2.0) != 0) {
            fprintf(stderr, "Secondary path estimation failed!\n");
            return 1;
        }

        /* ========== 2) 初始化 FxLMS 核心 ========== */
        if (fxlms_init(mu, (uint32_t)M) != 0) {
            fprintf(stderr, "fxlms_init failed\n");
            return 1;
        }

        /* 必须把估计得到的 S_hat 设置到 FxLMS */
        if (fxlms_set_secondary(S_hat, (uint32_t)M) != 0) {
            fprintf(stderr, "fxlms_set_secondary failed\n");
            fxlms_free();
            return 1;
        }

        /* ========== 3) 配置实时音频流：2输入(REF+ERR), 1输出 ========== */
        AudioIO_Params io = {
            .sampleRate      = SAMPLE_RATE,
            .framesPerBuffer = FRAME_SIZE,
            .inputChannels   = 2,   /* ref + err */
            .outputChannels  = 1,   /* control */
            .inputDevice     = -1,
            .outputDevice    = -1
        };

        PaStream *stream = NULL;

        if (AudioIO_openStream(&stream, &io, paCallback, NULL) != paNoError) {
            fprintf(stderr, "Error opening audio stream\n");
            fxlms_free();
            return 1;
        }

        printf("Press Ctrl+C to stop.\n");

        /* ========== 4) 启动实时 ANC ========== */
        if (AudioIO_startStream(stream) != paNoError) {
            fprintf(stderr, "Error starting audio stream\n");
            AudioIO_closeStream(stream);
            fxlms_free();
            return 1;
        }

        while (keepRunning) {
            Pa_Sleep(100);
        }

        /* ========== 5) 清理资源 ========== */
        AudioIO_closeStream(stream);
        fxlms_free();

        printf("ANC stopped.\n");
        return 0;
    }

    else
    {
        Simulation();
    }
    
}