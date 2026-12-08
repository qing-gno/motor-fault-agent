/*
 * fft_diag.c  --  电机振动信号频谱分析（第一步：FFT + 谱峰提取）
 *
 * 编译:  gcc fft_diag.c -o fft_diag -lm
 * 运行:  fft_diag              用合成信号自测（验证 FFT 是否正确）
 *        fft_diag data.txt     读取真实数据（每行一个采样值）
 *
 * 说明:  输出统一用英文，避免 Windows 控制台中文乱码。
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define PI 3.14159265358979323846
#define MAXN 65536

typedef struct {
    double re;
    double im;
} cplx;

static cplx   buf[MAXN];
static double sig[MAXN];
static double amp[MAXN];

/* ---------------- 基 2 迭代 FFT ---------------- */
static void fft(cplx *x, int n)
{
    int i, j, k, m;

    /* 位反转置换 */
    j = 0;
    for (i = 1; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1)
            j ^= bit;
        j ^= bit;
        if (i < j) {
            cplx t = x[i];
            x[i] = x[j];
            x[j] = t;
        }
    }

    /* 蝶形运算 */
    for (m = 2; m <= n; m <<= 1) {
        double ang = -2.0 * PI / m;
        cplx wlen;
        wlen.re = cos(ang);
        wlen.im = sin(ang);

        for (i = 0; i < n; i += m) {
            cplx w;
            w.re = 1.0;
            w.im = 0.0;

            for (k = 0; k < m / 2; k++) {
                cplx u = x[i + k];
                cplx v;
                v.re = x[i + k + m / 2].re * w.re - x[i + k + m / 2].im * w.im;
                v.im = x[i + k + m / 2].re * w.im + x[i + k + m / 2].im * w.re;

                x[i + k].re = u.re + v.re;
                x[i + k].im = u.im + v.im;
                x[i + k + m / 2].re = u.re - v.re;
                x[i + k + m / 2].im = u.im - v.im;

                cplx nw;
                nw.re = w.re * wlen.re - w.im * wlen.im;
                nw.im = w.re * wlen.im + w.im * wlen.re;
                w = nw;
            }
        }
    }
}

/* ---------------- 高斯随机数 (Box-Muller) ---------------- */
static double gauss(void)
{
    double u1, u2;
    do {
        u1 = (double)rand() / ((double)RAND_MAX + 1.0);
    } while (u1 <= 1e-12);
    u2 = (double)rand() / ((double)RAND_MAX + 1.0);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * PI * u2);
}

/* ---------------- 合成带轴承外圈故障的振动信号 ---------------- */
static void synth_signal(double *out, int n, double fs,
                         double fr, double bpfo, double noise_std)
{
    int i;
    double dt = 1.0 / fs;
    double f_res = 3000.0;        /* 结构共振频率 Hz */
    double tau   = 0.002;         /* 冲击衰减时间常数 s */
    double period = 1.0 / bpfo;   /* 故障冲击间隔 s */

    for (i = 0; i < n; i++) {
        double t = i * dt;
        double tp = fmod(t, period);
        double v;

        v  = 0.5 * sin(2.0 * PI * fr * t);                          /* 转频基线 */
        v += 1.0 * exp(-tp / tau) * sin(2.0 * PI * f_res * tp);     /* 故障冲击 */
        v += noise_std * gauss();                                   /* 噪声 */

        out[i] = v;
    }
}

/* ---------------- 读取 txt 数据（每行一个采样值） ---------------- */
static int load_txt(const char *path, double *out, int maxn)
{
    FILE *fp = fopen(path, "r");
    int n = 0;

    if (fp == NULL) {
        printf("[ERROR] cannot open file: %s\n", path);
        return -1;
    }
    while (n < maxn && fscanf(fp, "%lf", &out[n]) == 1)
        n++;
    fclose(fp);

    if (n < 1024) {
        printf("[ERROR] too few samples (%d). need at least 1024.\n", n);
        return -1;
    }
    return n;
}

/* ---------------- 取 n 为 2 的幂（向下取整，不超过数据长度） ---------------- */
static int floor_pow2(int n)
{
    int p = 1;
    while (p * 2 <= n)
        p *= 2;
    return p;
}

/* ---------------- 输出幅值最大的 k 个谱峰 ---------------- */
static void print_top_peaks(const double *a, int n, double fs, int k)
{
    int half = n / 2;
    int *idx = (int *)malloc(sizeof(int) * (size_t)half);
    double *val = (double *)malloc(sizeof(double) * (size_t)half);
    int cnt = 0;
    int i, p;

    if (idx == NULL || val == NULL) {
        printf("[ERROR] malloc failed\n");
        free(idx);
        free(val);
        return;
    }

    for (i = 2; i < half - 1; i++) {
        if (a[i] > a[i - 1] && a[i] >= a[i + 1]) {
            idx[cnt] = i;
            val[cnt] = a[i];
            cnt++;
        }
    }

    printf("\n  rank   freq(Hz)     amplitude\n");
    printf("  -----------------------------\n");
    for (p = 0; p < k && p < cnt; p++) {
        int best = p;
        int b;
        for (b = p + 1; b < cnt; b++) {
            if (val[b] > val[best])
                best = b;
        }
        if (best != p) {
            int ti = idx[p];
            double tv = val[p];
            idx[p] = idx[best];
            val[p] = val[best];
            idx[best] = ti;
            val[best] = tv;
        }
        printf("  %2d   %9.2f     %.6f\n", p + 1,
               idx[p] * fs / (double)n, val[p]);
    }

    free(idx);
    free(val);
}

int main(int argc, char *argv[])
{
    double fs = 12000.0;      /* 采样率 Hz，CWRU 12k 数据对应 12000 */
    double fr = 29.95;        /* 转频 Hz = 1797 rpm / 60 */
    double bpfo = 107.36;     /* 外圈故障特征频率 Hz = 3.5848 * fr */
    double noise_std = 0.15;
    int n;
    int i;
    FILE *fp;

    /* ---- 取数据 ---- */
    if (argc >= 2) {
        int raw = load_txt(argv[1], sig, MAXN);
        if (raw < 0)
            return 1;
        n = floor_pow2(raw);
        printf("[INFO] loaded %d samples from %s, using %d for FFT\n",
               raw, argv[1], n);
        printf("[INFO] sampling rate assumed %.0f Hz\n", fs);
    } else {
        n = 4096;
        srand(20261208);
        synth_signal(sig, n, fs, fr, bpfo, noise_std);
        printf("[INFO] no input file, using synthetic signal (self-test)\n");
        printf("[INFO] samples=%d  fs=%.0f Hz\n", n, fs);
        printf("[INFO] expected peaks: rotation %.2f Hz, BPFO %.2f Hz\n",
               fr, bpfo);
    }

    /* ---- FFT ---- */
    for (i = 0; i < n; i++) {
        buf[i].re = sig[i];
        buf[i].im = 0.0;
    }
    fft(buf, n);

    for (i = 0; i < n / 2; i++)
        amp[i] = 2.0 * sqrt(buf[i].re * buf[i].re + buf[i].im * buf[i].im) / n;

    /* ---- 谱峰 ---- */
    print_top_peaks(amp, n, fs, 8);

    /* ---- 导出频谱 ---- */
    fp = fopen("spectrum.csv", "w");
    if (fp != NULL) {
        fprintf(fp, "freq_hz,amplitude\n");
        for (i = 0; i < n / 2; i++)
            fprintf(fp, "%.3f,%.6f\n", i * fs / (double)n, amp[i]);
        fclose(fp);
        printf("\n[INFO] spectrum written to spectrum.csv\n");
    } else {
        printf("\n[WARN] cannot write spectrum.csv\n");
    }

    return 0;
}
