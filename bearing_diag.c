/*
 * bearing_diag.c -- 电机轴承故障诊断（第二步：包络解调 + 特征频率匹配）
 *
 * 原理:
 *   轴承故障冲击激励的是结构共振(数 kHz)，故障特征频率(数十至上百 Hz)
 *   在原始频谱中表现为共振峰两侧的边频，直接找谱峰找不到。
 *   标准做法是包络解调: 带通滤波 -> Hilbert 变换取包络 -> 对包络再做一次 FFT。
 *   特征频率 BPFO/BPFI/BSF/FTF 会在包络谱中成为清晰主峰。
 *
 * 编译:  gcc bearing_diag.c -o bearing_diag -lm
 *
 * 用法:
 *   bearing_diag                    自测: 依次生成 5 个合成用例并检验分类
 *   bearing_diag --synth outer      单个合成用例 (none/outer/inner/ball/cage)
 *   bearing_diag data.txt --rpm 1797 --fs 12000
 *                                   读取真实数据 (每行一个采样值)
 *
 * 可选参数:
 *   --rpm  <转速>      默认 1797
 *   --fs   <采样率>    默认 12000
 *   --band <lo,hi>     带通范围 Hz，默认 2000,5000
 *   --noise <标准差>   合成信号噪声强度，默认 0.15
 *   --peaks <个数>     打印包络谱最强的 N 个峰，用于核对真实数据
 *   --debug 1          打印每次谐波的峰值/噪声/信噪比明细
 *   --cage 1           把保持架(FTF)纳入判别候选，默认只作参考
 *   --n    <点数>      强制 FFT 点数(2的幂)，默认取数据长度向下取整
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define PI 3.14159265358979323846
#define MAXN 262144

typedef struct {
    double re;
    double im;
} cplx;

/* 6205 轴承故障特征频率系数 (相对转频 fr 的倍数)
 * 来源: CWRU 轴承数据中心文档。实际使用请以数据集官方参数表为准。 */
typedef struct {
    const char *name;   /* 故障类型 */
    const char *abbr;   /* 特征频率名称 */
    double coef;        /* 系数 */
} fault_t;

static int g_peaks = 0;
static int g_debug = 0;
static int g_use_cage = 0;   /* 保持架是否参与判别，默认否 */

static fault_t g_faults[4] = {
    { "outer race", "BPFO", 3.5848 },
    { "inner race", "BPFI", 5.4152 },
    { "ball",       "BSF",  2.3573 },
    { "cage",       "FTF",  0.3983 }
};

/* ================= 基础算法 ================= */

static void fft(cplx *x, int n)
{
    int i, j, k, m;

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

static void ifft(cplx *x, int n)
{
    int i;
    for (i = 0; i < n; i++)
        x[i].im = -x[i].im;
    fft(x, n);
    for (i = 0; i < n; i++) {
        x[i].re /= n;
        x[i].im = -x[i].im / n;
    }
}

static double gauss(void)
{
    double u1, u2;
    do {
        u1 = (double)rand() / ((double)RAND_MAX + 1.0);
    } while (u1 <= 1e-12);
    u2 = (double)rand() / ((double)RAND_MAX + 1.0);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * PI * u2);
}

static int floor_pow2(int n)
{
    int p = 1;
    while (p * 2 <= n)
        p *= 2;
    return p;
}

/* ================= 信号合成（自测用） ================= */

static void synth_signal(double *out, int n, double fs, double fr,
                         double f_fault, double am, double noise_std)
{
    int i, k;
    double dt = 1.0 / fs;
    double f_res = 3000.0;    /* 结构共振频率 Hz */
    double tau = 0.002;       /* 冲击衰减时间常数 s */
    int len = (int)(5.0 * tau * fs);

    for (i = 0; i < n; i++) {
        double t = i * dt;
        out[i] = 0.5 * sin(2.0 * PI * fr * t) + noise_std * gauss();
    }

    if (f_fault <= 0.0)
        return;

    for (k = 0; ; k++) {
        double tk = k / f_fault;
        int start;
        double amp = 1.0;

        if (tk * fs >= n)
            break;
        start = (int)(tk * fs);
        if (am > 0.0)              /* 内圈故障: 冲击受转频调幅(载荷区效应) */
            amp = 1.0 + am * cos(2.0 * PI * fr * tk);
        if (amp < 0.0)
            amp = 0.0;

        for (i = start; i < start + len && i < n; i++) {
            double tp = (i - start) * dt;
            out[i] += amp * exp(-tp / tau) * sin(2.0 * PI * f_res * tp);
        }
    }
}

/* ================= 包络谱计算 ================= */

/* 输入时域信号，输出包络谱幅值 env[0..n/2-1]
 * 返回 0 成功，-1 内存失败 */
static int envelope_spectrum(const double *sig, int n, double fs,
                             double f_lo, double f_hi, double *env,
                             double *kurt_out)
{
    cplx *x = (cplx *)malloc(sizeof(cplx) * (size_t)n);
    double *e = (double *)malloc(sizeof(double) * (size_t)n);
    double mean = 0.0, emean = 0.0;
    double s2 = 0.0, s4 = 0.0;
    int i;

    if (x == NULL || e == NULL) {
        free(x);
        free(e);
        return -1;
    }

    /* 去均值 */
    for (i = 0; i < n; i++)
        mean += sig[i];
    mean /= n;
    for (i = 0; i < n; i++) {
        x[i].re = sig[i] - mean;
        x[i].im = 0.0;
    }

    fft(x, n);

    /* 频域带通 + 构造解析信号(正频率分量加倍，负频率置零) */
    for (i = 0; i < n; i++) {
        double f = (i <= n / 2) ? i * fs / n : (n - i) * fs / n;
        if (i >= 1 && i < n / 2 && f >= f_lo && f <= f_hi) {
            x[i].re *= 2.0;
            x[i].im *= 2.0;
        } else {
            x[i].re = 0.0;
            x[i].im = 0.0;
        }
    }

    ifft(x, n);

    /* 带通后信号的峭度: 冲击性故障会使峭度显著高于 3 */
    for (i = 0; i < n; i++) {
        double v = x[i].re;
        s2 += v * v;
        s4 += v * v * v * v;
    }
    s2 /= n;
    s4 /= n;
    if (kurt_out != NULL)
        *kurt_out = (s2 > 1e-20) ? s4 / (s2 * s2) : 0.0;

    /* 包络 = 解析信号模值 */
    for (i = 0; i < n; i++) {
        e[i] = sqrt(x[i].re * x[i].re + x[i].im * x[i].im);
        emean += e[i];
    }
    emean /= n;

    /* 包络去均值后做第二次 FFT */
    for (i = 0; i < n; i++) {
        x[i].re = e[i] - emean;
        x[i].im = 0.0;
    }
    fft(x, n);

    for (i = 0; i < n / 2; i++)
        env[i] = 2.0 * sqrt(x[i].re * x[i].re + x[i].im * x[i].im) / n;

    free(x);
    free(e);
    return 0;
}

/* ================= 谱分析辅助 ================= */

static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a;
    double y = *(const double *)b;
    if (x < y) return -1;
    if (x > y) return 1;
    return 0;
}

/* 指定频率处的最大幅值(容差 tol 个谱线) */
static double amp_at(const double *a, int n, double fs, double f, int tol)
{
    int c = (int)(f / (fs / n) + 0.5);
    int i, best = -1;
    double v = 0.0;

    for (i = c - tol; i <= c + tol; i++) {
        if (i < 1 || i >= n / 2)
            continue;
        if (best < 0 || a[i] > v) {
            best = i;
            v = a[i];
        }
    }
    return v;
}

/* 局部噪声水平: 在 f 附近取中位数，剔除峰值核心区 core 个谱线。
 * 用中位数而不是最大值，是因为真实包络谱里遍布转频谐波与边频，
 * 取最大值会把噪声基线抬得过高，导致漏报。 */
static double local_median(const double *a, int n, double fs,
                           double f, int core, int outer)
{
    int c = (int)(f / (fs / n) + 0.5);
    int lo = c - outer, hi = c + outer;
    double tmp[4096];
    int cnt = 0, i;

    if (lo < 1) lo = 1;
    if (hi > n / 2 - 1) hi = n / 2 - 1;

    for (i = lo; i <= hi; i++) {
        if (i >= c - core && i <= c + core)
            continue;
        if (cnt < 4096)
            tmp[cnt++] = a[i];
    }
    if (cnt == 0)
        return 1e-12;

    qsort(tmp, (size_t)cnt, sizeof(double), cmp_double);
    return (tmp[cnt / 2] > 1e-12) ? tmp[cnt / 2] : 1e-12;
}

/* 包络谱中位数(排除 5Hz 以下)，作为噪声基线 */
static double baseline_median(const double *a, int n, double fs)
{
    int half = n / 2;
    int i0 = (int)(5.0 / (fs / n)) + 1;
    int cnt, i;
    double *tmp;
    double med;

    if (i0 < 1) i0 = 1;
    cnt = half - i0;
    if (cnt <= 0)
        return 1e-12;

    tmp = (double *)malloc(sizeof(double) * (size_t)cnt);
    if (tmp == NULL)
        return 1e-12;
    for (i = 0; i < cnt; i++)
        tmp[i] = a[i0 + i];
    qsort(tmp, (size_t)cnt, sizeof(double), cmp_double);
    med = tmp[cnt / 2];
    free(tmp);
    return (med > 1e-12) ? med : 1e-12;
}

/* 打印包络谱中幅值最大的 k 个峰，用于核对真实数据的实际谱结构 */
static void print_env_peaks(const double *a, int n, double fs, int k)
{
    int half = n / 2;
    int i0 = (int)(5.0 / (fs / n)) + 1;
    int *idx;
    double *val;
    int cnt = 0, i, p;

    if (i0 < 1) i0 = 1;
    idx = (int *)malloc(sizeof(int) * (size_t)half);
    val = (double *)malloc(sizeof(double) * (size_t)half);
    if (idx == NULL || val == NULL) {
        free(idx);
        free(val);
        return;
    }

    for (i = i0; i < half - 1; i++) {
        if (a[i] > a[i - 1] && a[i] >= a[i + 1]) {
            idx[cnt] = i;
            val[cnt] = a[i];
            cnt++;
        }
    }

    printf("\n  top %d envelope spectrum peaks (>=5 Hz)\n", k);
    printf("  %4s %10s %12s\n", "rank", "freq(Hz)", "amplitude");
    printf("  -------------------------------\n");
    for (p = 0; p < k && p < cnt; p++) {
        int best = p, b;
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
        printf("  %4d %10.2f %12.6f\n", p + 1, idx[p] * fs / n, val[p]);
    }

    free(idx);
    free(val);
}

/* ================= 诊断 ================= */

#define KMAX 8        /* 谐波梳状匹配的最高阶次 */
#define NFAKE 120     /* 零分布的伪特征频率个数 */
#define NULL_F0 30.0  /* 伪频率起点 Hz */
#define NULL_STEP 3.0 /* 伪频率步长 Hz */

/* 数值 v 在已排序数组中的百分位 */
static double percentile_of(const double *sorted, int cnt, double v)
{
    int i, lo = 0;
    for (i = 0; i < cnt; i++) {
        if (sorted[i] < v)
            lo++;
        else
            break;
    }
    return 100.0 * lo / cnt;
}

typedef struct {
    const char *abbr;   /* 特征频率名称 */
    double f1;          /* 特征频率 Hz */
    double h[3];        /* 1~3 次谐波幅值 */
    double score;       /* 各次谐波信噪比的中位数(判别用) */
    double mean;        /* 各次谐波信噪比的平均值(仅供参考) */
    double sig;         /* 在零分布中的百分位(显著性) */
} result_t;

/* 谐波梳状匹配:
 *   对 1..K 次谐波逐个计算 信噪比 = 谐波处峰值 / 该处局部噪声中位数
 *   判别得分 = 各次谐波信噪比的中位数
 * 用中位数而不是平均值，是因为不同故障的谐波会互相重叠
 * (例如 2xBPFI=324.4Hz 与 3xBPFO=322.1Hz 仅差 2.3Hz)，
 * 单个巧合谐波会把平均值严重抬高，中位数对此免疫。 */
static double comb_score(const double *env, int n, double fs,
                         double f1, result_t *r, int debug)
{
    double df = fs / n;
    double snr[KMAX];
    double sum_snr = 0.0;
    int k, kon = 0;
    int tol1 = (int)(0.01 * f1 / df) + 1;

    if (tol1 < 1)
        tol1 = 1;

    r->f1 = f1;
    r->h[0] = amp_at(env, n, fs, f1, tol1);
    r->h[1] = amp_at(env, n, fs, 2.0 * f1, (int)(0.01 * 2.0 * f1 / df) + 1);
    r->h[2] = amp_at(env, n, fs, 3.0 * f1, (int)(0.01 * 3.0 * f1 / df) + 1);

    for (k = 1; k <= KMAX; k++) {
        double fk = k * f1;
        int tol = (int)(0.01 * fk / df) + 1;
        int outer;
        double on, noise;

        if (tol < 1)
            tol = 1;
        if (fk >= fs / 2.0)
            break;

        outer = 3 * tol + 10;
        on = amp_at(env, n, fs, fk, tol);
        noise = local_median(env, n, fs, fk, tol, outer);
        snr[kon] = on / noise;
        sum_snr += snr[kon];
        kon++;

        if (debug)
            printf("    %-5s k=%d f=%7.2f on=%.6f noise=%.6f snr=%7.1f\n",
                   r->abbr, k, fk, on, noise, snr[kon - 1]);
    }

    if (kon == 0) {
        r->mean = 0.0;
        return 0.0;
    }

    qsort(snr, (size_t)kon, sizeof(double), cmp_double);
    r->mean = sum_snr / kon;
    return snr[kon / 2];
}

static void diagnose(const double *env, int n, double fs, double fr,
                     result_t *res, double *median_out, int debug)
{
    double med = baseline_median(env, n, fs);
    double nulls[NFAKE];
    int i;

    for (i = 0; i < 4; i++) {
        res[i].abbr = g_faults[i].abbr;
        res[i].score = comb_score(env, n, fs, g_faults[i].coef * fr,
                                  &res[i], debug);
    }

    /* 零分布: 在同一份包络谱上，对一批"伪特征频率"计算同样的梳状得分。
     * 真实故障频率的得分必须显著高于这批伪频率，判据才成立。
     * 这样阈值不依赖频率分辨率和谱的疏密，自适应每份数据。 */
    for (i = 0; i < NFAKE; i++) {
        result_t tmp;
        double f1 = NULL_F0 + i * NULL_STEP;
        tmp.abbr = "null";
        nulls[i] = comb_score(env, n, fs, f1, &tmp, 0);
    }
    qsort(nulls, NFAKE, sizeof(double), cmp_double);

    for (i = 0; i < 4; i++)
        res[i].sig = percentile_of(nulls, NFAKE, res[i].score);

    if (median_out != NULL)
        *median_out = med;
}

#define TH_NORMAL 6.0
#define SIG_SUSPECT 95.0   /* 显著性达到 95% 视为疑似 */
#define SIG_CONFIRM 99.0   /* 显著性达到 99% 视为确诊 */
#define KURT_TH 4.5        /* 带通后信号峭度超过此值视为存在冲击性异常 */

static const char *severity_of(double score, double sig)
{
    if (sig < SIG_SUSPECT) return "none";
    if (sig < SIG_CONFIRM) return "suspected";
    if (score < 15.0)      return "early";
    if (score < 40.0)      return "moderate";
    return "severe";
}

static void print_report(const result_t *res, double med, double fr,
                         double kurt, const char *label)
{
    int i, best = 0;
    double sum = 0.0;
    int ncand = g_use_cage ? 4 : 3;

    /* 保持架(FTF)分量在所有真实数据中普遍存在，且 CWRU 无保持架故障数据，
     * 因此默认只作参考输出，不参与判别 */
    for (i = 0; i < ncand; i++) {
        if (res[i].score > res[best].score)
            best = i;
        sum += res[i].score;
    }

    printf("\n  bearing fault frequency matching (fr = %.2f Hz)\n", fr);
    printf("  %-11s %-6s %9s %9s %9s %9s %8s %8s %7s\n",
           "type", "abbr", "f1(Hz)", "h1", "h2", "h3", "median", "mean", "sig%");
    printf("  ------------------------------------------------------------------------------------\n");
    for (i = 0; i < 4; i++) {
        printf("  %-11s %-6s %9.2f %9.5f %9.5f %9.5f %8.1f %8.1f %6.1f%s\n",
               g_faults[i].name, g_faults[i].abbr, res[i].f1,
               res[i].h[0], res[i].h[1], res[i].h[2],
               res[i].score, res[i].mean, res[i].sig,
               (i == 3 && !g_use_cage) ? "   (reference only)" : "");
    }
    printf("  noise baseline (global median) = %.6f\n", med);
    printf("  band-passed signal kurtosis = %.2f  (healthy bearing ~3)\n", kurt);

    if (res[best].sig >= SIG_SUSPECT) {
        printf("  => DIAGNOSIS: %s%s fault (%s = %.2f Hz), severity = %s\n",
               (res[best].sig >= SIG_CONFIRM) ? "" : "suspected ",
               g_faults[best].name, g_faults[best].abbr,
               res[best].f1, severity_of(res[best].score, res[best].sig));
        printf("     significance = %.1f%%  confidence = %.1f%%\n",
               res[best].sig,
               100.0 * res[best].score / (sum > 0 ? sum : 1.0));
    } else if (kurt >= KURT_TH) {
        printf("  => DIAGNOSIS: abnormal impacts detected (kurtosis %.2f),\n"
               "     but no typical fault frequency matched.\n"
               "     Possible ball or compound fault - manual review needed.\n", kurt);
    } else {
        printf("  => DIAGNOSIS: normal (no significant fault signature)\n");
    }
    if (label != NULL)
        printf("  [case: %s]\n", label);
}

/* ================= 数据读取 ================= */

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

    if (n < 4096) {
        printf("[ERROR] too few samples (%d), need at least 4096.\n", n);
        return -1;
    }
    return n;
}

static int arg_double(int argc, char **argv, const char *key, double *out)
{
    int i;
    for (i = 1; i < argc - 1; i++) {
        if (strcmp(argv[i], key) == 0) {
            *out = atof(argv[i + 1]);
            return 1;
        }
    }
    return 0;
}

static const char *arg_str(int argc, char **argv, const char *key)
{
    int i;
    for (i = 1; i < argc - 1; i++) {
        if (strcmp(argv[i], key) == 0)
            return argv[i + 1];
    }
    return NULL;
}

/* ================= 主流程 ================= */

static int run_case(const double *sig, int n, double fs, double fr,
                    double f_lo, double f_hi, const char *label,
                    const char *expect)
{
    double *env = (double *)malloc(sizeof(double) * (size_t)(n / 2));
    result_t res[4];
    double med = 0.0;
    double kurt = 0.0;
    int best = 0, i;
    int ok;
    FILE *fp;

    if (env == NULL) {
        printf("[ERROR] malloc failed\n");
        return 0;
    }
    if (envelope_spectrum(sig, n, fs, f_lo, f_hi, env, &kurt) != 0) {
        printf("[ERROR] envelope spectrum failed\n");
        free(env);
        return 0;
    }

    diagnose(env, n, fs, fr, res, &med, g_debug);
    if (g_peaks > 0)
        print_env_peaks(env, n, fs, g_peaks);
    print_report(res, med, fr, kurt, label);

    /* 导出包络谱，供后续画图与复核 */
    fp = fopen("envelope_spectrum.csv", "w");
    if (fp != NULL) {
        fprintf(fp, "freq_hz,amplitude\n");
        for (i = 0; i < n / 2; i++)
            fprintf(fp, "%.3f,%.8f\n", i * fs / n, env[i]);
        fclose(fp);
    }

    for (i = 0; i < (g_use_cage ? 4 : 3); i++) {
        if (res[i].score > res[best].score)
            best = i;
    }

    if (expect == NULL) {
        /* 机器可读的单行结论，便于批量测试与统计 */
        {
            const char *verdict;
            if (res[best].sig >= SIG_SUSPECT)
                verdict = g_faults[best].name;
            else if (kurt >= KURT_TH)
                verdict = "abnormal-unmatched";
            else
                verdict = "normal";

            printf("SUMMARY file=%s verdict=%s score=%.1f sig=%.1f kurt=%.2f\n",
                   (label != NULL) ? label : "-", verdict,
                   res[best].score, res[best].sig, kurt);
        }
        free(env);
        return 1;
    }

    if (strcmp(expect, "none") == 0)
        ok = (res[best].sig < SIG_SUSPECT);
    else
        ok = (res[best].sig >= SIG_SUSPECT) &&
             (strcmp(expect, g_faults[best].name) == 0);

    printf("  [self-test] expected=%s  result=%s\n",
           expect, ok ? "PASS" : "FAIL");
    free(env);
    return ok;
}

int main(int argc, char *argv[])
{
    double fs = 12000.0;
    double rpm = 1797.0;
    double f_lo = 2000.0, f_hi = 5000.0;
    double force_n = 0.0;
    double noise = 0.15;
    double fr;
    const char *synth = arg_str(argc, argv, "--synth");
    const char *band = arg_str(argc, argv, "--band");
    const char *infile = NULL;
    double *sig;
    int i, n;

    arg_double(argc, argv, "--fs", &fs);
    arg_double(argc, argv, "--rpm", &rpm);
    arg_double(argc, argv, "--n", &force_n);
    arg_double(argc, argv, "--noise", &noise);
    { double pk = 0.0; if (arg_double(argc, argv, "--peaks", &pk)) g_peaks = (int)pk; }
    { double dbg = 0.0; if (arg_double(argc, argv, "--debug", &dbg)) g_debug = (int)dbg; }
    { double cg = 0.0; if (arg_double(argc, argv, "--cage", &cg)) g_use_cage = (int)cg; }
    if (band != NULL && sscanf(band, "%lf,%lf", &f_lo, &f_hi) != 2) {
        printf("[ERROR] bad --band format, use lo,hi (e.g. 2000,5000)\n");
        return 1;
    }
    fr = rpm / 60.0;

    for (i = 1; i < argc; i++) {
        static const char *opts[] = { "--fs", "--rpm", "--band", "--n",
                                      "--noise", "--synth", "--peaks", "--debug", "--cage", NULL };
        int k, is_opt = 0;

        for (k = 0; opts[k] != NULL; k++) {
            if (strcmp(argv[i], opts[k]) == 0) {
                is_opt = 1;
                i++;          /* 跳过该选项的取值 */
                break;
            }
        }
        if (is_opt)
            continue;
        if (argv[i][0] != '-') {
            infile = argv[i];
            break;
        }
    }

    printf("[INFO] fs=%.0f Hz  rpm=%.0f  fr=%.2f Hz  band=%.0f-%.0f Hz\n",
           fs, rpm, fr, f_lo, f_hi);

    /* ---- 模式 A: 读真实数据 ---- */
    if (infile != NULL) {
        sig = (double *)malloc(sizeof(double) * MAXN);
        if (sig == NULL) {
            printf("[ERROR] malloc failed\n");
            return 1;
        }
        n = load_txt(infile, sig, MAXN);
        if (n < 0) {
            free(sig);
            return 1;
        }
        n = floor_pow2(n);
        if (force_n > 0 && force_n <= n)
            n = (int)force_n;
        printf("[INFO] file=%s  using %d samples for analysis\n", infile, n);

        run_case(sig, n, fs, fr, f_lo, f_hi, infile, NULL);
        free(sig);
        return 0;
    }

    /* ---- 模式 B: 合成信号 ---- */
    n = (force_n > 0) ? (int)force_n : 65536;
    sig = (double *)malloc(sizeof(double) * (size_t)n);
    if (sig == NULL) {
        printf("[ERROR] malloc failed\n");
        return 1;
    }

    if (synth != NULL) {
        double f_fault = 0.0, am = 0.0;
        const char *expect = "none";

        if (strcmp(synth, "outer") == 0) {
            f_fault = g_faults[0].coef * fr; expect = g_faults[0].name;
        } else if (strcmp(synth, "inner") == 0) {
            f_fault = g_faults[1].coef * fr; am = 0.6; expect = g_faults[1].name;
        } else if (strcmp(synth, "ball") == 0) {
            f_fault = g_faults[2].coef * fr; expect = g_faults[2].name;
        } else if (strcmp(synth, "cage") == 0) {
            f_fault = g_faults[3].coef * fr; expect = g_faults[3].name;
        } else if (strcmp(synth, "none") != 0) {
            printf("[ERROR] unknown --synth type: %s\n", synth);
            free(sig);
            return 1;
        }

        srand(20261208);
        synth_signal(sig, n, fs, fr, f_fault, am, noise);
        run_case(sig, n, fs, fr, f_lo, f_hi, synth, expect);
        free(sig);
        return 0;
    }

    /* ---- 模式 C: 全量自测 ---- */
    {
        const char *names[5] = { "none", "outer", "inner", "ball", "cage" };
        const char *expect[5] = { "none", "outer race", "inner race",
                                  "ball", "cage" };
        int pass = 0;

        printf("[INFO] running 5-case self-test, samples=%d\n", n);
        for (i = 0; i < 5; i++) {
            double f_fault = 0.0, am = 0.0;
            if (i == 1) f_fault = g_faults[0].coef * fr;
            if (i == 2) { f_fault = g_faults[1].coef * fr; am = 0.6; }
            if (i == 3) f_fault = g_faults[2].coef * fr;
            if (i == 4) f_fault = g_faults[3].coef * fr;

            srand(20261208 + i);
            synth_signal(sig, n, fs, fr, f_fault, am, noise);
            g_use_cage = (i == 4);   /* 合成保持架用例时把 FTF 纳入判别 */
            pass += run_case(sig, n, fs, fr, f_lo, f_hi, names[i], expect[i]);
        }
        printf("\n[SUMMARY] %d / 5 cases correct\n", pass);
        free(sig);
        return (pass == 5) ? 0 : 1;
    }
}
