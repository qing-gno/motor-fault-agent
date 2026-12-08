/*
 * motor_agent.c -- 矿用电机轴承故障诊断智能 Agent（完整版）
 *
 * 流程:
 *   1. 读振动数据 -> 包络解调 -> 谐波梳状匹配 -> 零分布显著性 -> 峭度 -> 诊断结论
 *   2. 自然语言场景描述 -> 参数提取(转速) + 检修建议生成(大模型 / 内置知识库兜底)
 *   3. 生成 HTML 报告(内嵌 SVG 包络谱图)
 *
 * 编译:
 *   gcc motor_agent.c -o motor_agent.exe -lm
 *
 * 用法:
 *   motor_agent.exe data.txt --rpm 1797 --desc "矿用输送机主电机驱动端轴承"
 *   motor_agent.exe data.txt --desc "转速1750的通风机电机"   (转速可由描述自动提取)
 *   motor_agent.exe --selftest          用合成信号自测算法
 *   motor_agent.exe --selftest-api      自测大模型返回解析
 *
 * 大模型配置(环境变量):
 *   API_KEY    必填，例如 sk-xxxx
 *   API_BASE   选填，默认 https://api.deepseek.com/chat/completions
 *   API_MODEL  选填，默认 deepseek-chat
 *   未配置 API_KEY 时自动改用内置知识库，并在报告中标注。
 *
 * 诊断算法说明见 README.md。
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define PI 3.14159265358979323846
#define MAXN 262144
#define MAXBUF 262144

#define KMAX 8         /* 谐波梳状匹配的最高阶次 */
#define NFAKE 120      /* 零分布的伪特征频率个数 */
#define NULL_F0 30.0   /* 伪频率起点 Hz */
#define NULL_STEP 3.0  /* 伪频率步长 Hz */

#define SIG_SUSPECT 95.0
#define SIG_CONFIRM 99.0
#define KURT_TH 4.5

typedef struct {
    double re;
    double im;
} cplx;

/* 6205 轴承故障特征频率系数(相对转频 fr 的倍数)
 * 来源: CWRU 轴承数据中心文档。实际使用请以数据集官方参数表为准。 */
typedef struct {
    const char *name;
    const char *abbr;
    double coef;
} fault_t;

static fault_t g_faults[4] = {
    { "outer race", "BPFO", 3.5848 },
    { "inner race", "BPFI", 5.4152 },
    { "ball",       "BSF",  2.3573 },
    { "cage",       "FTF",  0.3983 }
};

static int g_debug = 0;
static int g_use_cage = 0;   /* 保持架是否参与判别，默认否 */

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

static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a;
    double y = *(const double *)b;
    if (x < y) return -1;
    if (x > y) return 1;
    return 0;
}

/* ================= 合成信号(自测用) ================= */

static void synth_signal(double *out, int n, double fs, double fr,
                         double f_fault, double am, double noise_std)
{
    int i, k;
    double dt = 1.0 / fs;
    double f_res = 3000.0;
    double tau = 0.002;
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
        if (am > 0.0)
            amp = 1.0 + am * cos(2.0 * PI * fr * tk);
        if (amp < 0.0)
            amp = 0.0;

        for (i = start; i < start + len && i < n; i++) {
            double tp = (i - start) * dt;
            out[i] += amp * exp(-tp / tau) * sin(2.0 * PI * f_res * tp);
        }
    }
}

/* ================= 包络谱 + 峭度 ================= */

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

    for (i = 0; i < n; i++)
        mean += sig[i];
    mean /= n;
    for (i = 0; i < n; i++) {
        x[i].re = sig[i] - mean;
        x[i].im = 0.0;
    }

    fft(x, n);

    /* 频域带通 + 构造解析信号(正频率加倍，负频率置零) */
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

    /* 带通后信号峭度: 冲击性故障使峭度显著高于 3 */
    for (i = 0; i < n; i++) {
        double v = x[i].re;
        s2 += v * v;
        s4 += v * v * v * v;
    }
    s2 /= n;
    s4 /= n;
    if (kurt_out != NULL)
        *kurt_out = (s2 > 1e-20) ? s4 / (s2 * s2) : 0.0;

    for (i = 0; i < n; i++) {
        e[i] = sqrt(x[i].re * x[i].re + x[i].im * x[i].im);
        emean += e[i];
    }
    emean /= n;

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

/* 局部噪声水平: f 附近的中位数，剔除峰值核心区 core 个谱线 */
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

/* ================= 诊断 ================= */

typedef struct {
    const char *abbr;
    double f1;
    double h[3];
    double score;
    double mean;
    double sig;
} result_t;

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

    /* 零分布: 同一份包络谱上，对一批伪特征频率算同样的梳状得分 */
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

static const char *severity_of(double score, double sig)
{
    if (sig < SIG_SUSPECT) return "none";
    if (sig < SIG_CONFIRM) return "suspected";
    if (score < 15.0)      return "early";
    if (score < 40.0)      return "moderate";
    return "severe";
}

/* 诊断结论: 返回 best 下标，同时给出 verdict 字符串 */
static int verdict_of(const result_t *res, double kurt, const char **verdict)
{
    int i, best = 0;
    int ncand = g_use_cage ? 4 : 3;

    for (i = 0; i < ncand; i++) {
        if (res[i].score > res[best].score)
            best = i;
    }

    if (res[best].sig >= SIG_SUSPECT)
        *verdict = g_faults[best].name;
    else if (kurt >= KURT_TH)
        *verdict = "abnormal-unmatched";
    else
        *verdict = "normal";

    return best;
}

static void print_report(const result_t *res, double med, double fr,
                         double kurt, const char *label)
{
    int i, best;
    const char *verdict;
    double sum = 0.0;
    int ncand = g_use_cage ? 4 : 3;

    best = verdict_of(res, kurt, &verdict);
    for (i = 0; i < ncand; i++)
        sum += res[i].score;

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

/* ================= 大模型调用 ================= */

static void json_write_escaped(FILE *fp, const char *s)
{
    for (; *s; s++) {
        unsigned char c = (unsigned char)*s;
        switch (c) {
        case '"':  fputs("\\\"", fp); break;
        case '\\': fputs("\\\\", fp); break;
        case '\n': fputs("\\n", fp);  break;
        case '\r': fputs("\\r", fp);  break;
        case '\t': fputs("\\t", fp);  break;
        default:
            if (c < 0x20)
                fprintf(fp, "\\u%04x", c);
            else
                fputc(c, fp);
        }
    }
}

/* 从 OpenAI 兼容格式的响应里取出 choices[0].message.content，并还原转义 */
static int extract_content(const char *json, char *out, size_t out_size)
{
    const char *p = strstr(json, "\"content\"");
    size_t o = 0;

    if (p == NULL)
        return -1;
    p = strchr(p, ':');
    if (p == NULL)
        return -1;
    p++;
    while (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r')
        p++;
    if (*p != '"')
        return -1;
    p++;

    while (*p && o + 1 < out_size) {
        if (*p == '\\') {
            p++;
            switch (*p) {
            case 'n': out[o++] = '\n'; p++; break;
            case 'r': out[o++] = '\r'; p++; break;
            case 't': out[o++] = '\t'; p++; break;
            case '"': out[o++] = '"';  p++; break;
            case '\\': out[o++] = '\\'; p++; break;
            case '/': out[o++] = '/';  p++; break;
            case 'u': {
                unsigned code = 0;
                int j;
                p++;
                for (j = 0; j < 4 && *p; j++, p++) {
                    char ch = *p;
                    unsigned v;
                    if (ch >= '0' && ch <= '9') v = (unsigned)(ch - '0');
                    else if (ch >= 'a' && ch <= 'f') v = (unsigned)(ch - 'a' + 10);
                    else if (ch >= 'A' && ch <= 'F') v = (unsigned)(ch - 'A' + 10);
                    else break;
                    code = code * 16 + v;
                }
                if (code < 0x80) {
                    out[o++] = (char)code;
                } else if (code < 0x800) {
                    out[o++] = (char)(0xC0 | (code >> 6));
                    out[o++] = (char)(0x80 | (code & 0x3F));
                } else {
                    out[o++] = (char)(0xE0 | (code >> 12));
                    out[o++] = (char)(0x80 | ((code >> 6) & 0x3F));
                    out[o++] = (char)(0x80 | (code & 0x3F));
                }
                break;
            }
            default:
                out[o++] = *p;
                if (*p) p++;
                break;
            }
        } else if (*p == '"') {
            break;
        } else {
            out[o++] = *p++;
        }
    }
    out[o] = '\0';
    return 0;
}

/* 读取配置: 优先环境变量，其次同目录下的 api_key.txt
 * api_key.txt 格式（每行一项，第 2、3 行可省略）:
 *   第 1 行: API Key
 *   第 2 行: API_BASE，例如 https://api.deepseek.com/chat/completions
 *   第 3 行: API_MODEL，例如 deepseek-chat
 * 用文件而不是环境变量的好处: 录屏时不用把 Key 敲在屏幕上。 */
static void load_api_config(char *key, size_t key_size,
                            char *base, size_t base_size,
                            char *model, size_t model_size)
{
    const char *e;
    FILE *fp;
    char line[512];

    key[0] = '\0';
    base[0] = '\0';
    model[0] = '\0';

    e = getenv("API_KEY");
    if (e != NULL && *e != '\0')
        snprintf(key, key_size, "%s", e);
    e = getenv("API_BASE");
    if (e != NULL && *e != '\0')
        snprintf(base, base_size, "%s", e);
    e = getenv("API_MODEL");
    if (e != NULL && *e != '\0')
        snprintf(model, model_size, "%s", e);

    if (key[0] != '\0')
        return;

    fp = fopen("api_key.txt", "r");
    if (fp == NULL)
        return;

    if (fgets(line, sizeof(line), fp) != NULL) {
        size_t L = strlen(line);
        while (L > 0 && (line[L - 1] == '\n' || line[L - 1] == '\r' || line[L - 1] == ' '))
            line[--L] = '\0';
        if (L > 0)
            snprintf(key, key_size, "%s", line);
    }
    if (fgets(line, sizeof(line), fp) != NULL) {
        size_t L = strlen(line);
        while (L > 0 && (line[L - 1] == '\n' || line[L - 1] == '\r' || line[L - 1] == ' '))
            line[--L] = '\0';
        if (L > 0)
            snprintf(base, base_size, "%s", line);
    }
    if (fgets(line, sizeof(line), fp) != NULL) {
        size_t L = strlen(line);
        while (L > 0 && (line[L - 1] == '\n' || line[L - 1] == '\r' || line[L - 1] == ' '))
            line[--L] = '\0';
        if (L > 0)
            snprintf(model, model_size, "%s", line);
    }
    fclose(fp);
}

/* 调用大模型。成功返回 0，失败返回 -1。 */
static int call_llm(const char *system_prompt, const char *user_prompt,
                    char *out, size_t out_size)
{
    char keybuf[512], basebuf[512], modelbuf[256];
    const char *key, *base, *model;
    char url[512];
    char cmd[2048];
    char *raw;
    FILE *fq, *fp;
    size_t n = 0;
    int c;

    load_api_config(keybuf, sizeof(keybuf), basebuf, sizeof(basebuf),
                    modelbuf, sizeof(modelbuf));

    key = keybuf;
    base = (basebuf[0] != '\0') ? basebuf : "https://api.deepseek.com/chat/completions";
    model = (modelbuf[0] != '\0') ? modelbuf : "deepseek-chat";

    if (key[0] == '\0')
        return -1;

    snprintf(url, sizeof(url), "%s", base);

    fq = fopen("api_request.json", "w");
    if (fq == NULL)
        return -1;
    fprintf(fq, "{\"model\":\"%s\",\"messages\":[{\"role\":\"system\",\"content\":\"", model);
    json_write_escaped(fq, system_prompt);
    fprintf(fq, "\"},{\"role\":\"user\",\"content\":\"");
    json_write_escaped(fq, user_prompt);
    fprintf(fq, "\"}],\"temperature\":0.3}");
    fclose(fq);

    snprintf(cmd, sizeof(cmd),
             "curl -s --max-time 90 -X POST \"%s\" "
             "-H \"Content-Type: application/json\" "
             "-H \"Authorization: Bearer %s\" -d @api_request.json",
             url, key);

    raw = (char *)malloc(MAXBUF);
    if (raw == NULL)
        return -1;

    fp = popen(cmd, "r");
    if (fp == NULL) {
        free(raw);
        return -1;
    }
    while ((c = fgetc(fp)) != EOF && n + 1 < MAXBUF)
        raw[n++] = (char)c;
    raw[n] = '\0';
    pclose(fp);

    if (extract_content(raw, out, out_size) != 0) {
        fprintf(stderr, "[WARN] LLM response parse failed. raw head: %.200s\n", raw);
        free(raw);
        return -1;
    }

    free(raw);
    return 0;
}

/* ================= 内置知识库(无 API Key 时的兜底) ================= */

static const char *kb_lookup(const char *verdict)
{
    if (strcmp(verdict, "outer race") == 0)
        return "故障机理：外圈固定在轴承座内，故障点每转一周被滚动体碾压一次，"
               "冲击频率为 BPFO，特征明显、幅值大，通常是三类故障中最容易检出的。\n"
               "常见原因：安装不当、润滑不良、异物侵入、疲劳剥落。\n"
               "检修步骤：\n"
               "1. 停机、断电、挂牌上锁，确认设备完全静止；\n"
               "2. 拆卸端盖，检查外圈滚道剥落、裂纹与磨损；\n"
               "3. 测量轴承游隙与轴承座孔配合尺寸；\n"
               "4. 更换同型号轴承；\n"
               "5. 检查润滑脂牌号与填充量（一般填充腔体 1/3 至 1/2）；\n"
               "6. 复装后做振动复测，与基线对比。\n"
               "备件建议：同型号深沟球轴承、润滑脂、端盖密封件。\n"
               "风险提示：外圈故障扩展较快，剥落碎屑会加速滚道与滚动体损伤，"
               "建议尽快安排检修，避免发展为抱轴。";

    if (strcmp(verdict, "inner race") == 0)
        return "故障机理：内圈随轴旋转，故障点冲击频率为 BPFI，"
               "且幅值受转频调制（载荷区效应），是内圈故障的典型特征。\n"
               "常见原因：轴颈磨损或配合过松、轴弯曲、联轴器不对中、润滑不良。\n"
               "检修步骤：\n"
               "1. 停机、断电、挂牌上锁；\n"
               "2. 拆检内圈滚道，确认剥落位置与范围；\n"
               "3. 检查轴颈尺寸、圆度与键槽状态；\n"
               "4. 更换轴承，必要时修复轴颈或加装轴套；\n"
               "5. 用激光对中仪校正联轴器对中；\n"
               "6. 复装后振动复测。\n"
               "备件建议：轴承、轴套或轴颈修复件、联轴器弹性元件。\n"
               "风险提示：内圈故障会引起转子不平衡并进一步损伤轴颈，"
               "若同时存在不对中，单纯换轴承后故障会复发。";

    if (strcmp(verdict, "ball") == 0)
        return "故障机理：滚动体缺陷每转一周分别撞击内、外圈各一次，"
               "冲击频率约为 2×BSF，幅值受保持架转频 FTF 调制。\n"
               "常见原因：滚动体表面剥落、润滑不良、油液污染。\n"
               "检修步骤：\n"
               "1. 停机、断电、挂牌上锁；\n"
               "2. 拆检滚动体与保持架；\n"
               "3. 整体更换轴承（一般不单独更换滚动体）；\n"
               "4. 改善密封与过滤，检查油路；\n"
               "5. 复装后振动复测。\n"
               "备件建议：整套轴承、密封圈、滤芯。\n"
               "风险提示：滚动体故障的振动信号通常较弱，容易漏检，"
               "建议结合油液分析或内窥镜检查确认。";

    if (strcmp(verdict, "cage") == 0)
        return "故障机理：保持架故障特征频率为 FTF，常表现为间歇性冲击与异常噪声。\n"
               "常见原因：保持架变形、磨损、润滑不足。\n"
               "检修步骤：\n"
               "1. 停机、断电、挂牌上锁；\n"
               "2. 拆检保持架与滚子；\n"
               "3. 整体更换轴承；\n"
               "4. 检查润滑与密封；\n"
               "5. 复装后振动复测。\n"
               "备件建议：整套轴承、密封件。\n"
               "风险提示：保持架碎裂会导致滚子堆叠并迅速抱轴，属于高风险故障。";

    if (strcmp(verdict, "abnormal-unmatched") == 0)
        return "诊断说明：检测到明显的冲击性异常（带通后信号峭度显著偏高），"
               "但未匹配到轴承的典型故障特征频率。\n"
               "可能原因：\n"
               "1. 滚动体早期故障（特征频率本身较弱，易被其他分量掩盖）；\n"
               "2. 复合故障，多个故障特征频率相互干扰；\n"
               "3. 齿轮、联轴器或外部冲击源干扰；\n"
               "4. 传感器安装松动或采样参数不匹配。\n"
               "建议措施：\n"
               "1. 复核传感器安装、采样率与转速参数；\n"
               "2. 缩短监测周期，观察峭度与特征频率是否持续上升；\n"
               "3. 结合油液分析或内窥镜检查确认；\n"
               "4. 排查同一传动链上的齿轮与联轴器。\n"
               "备件建议：暂不指定，先完成确认性检查。\n"
               "风险提示：这是本方法的能力边界所在，"
               "未匹配不等于无故障，务必人工复核。";

    return "诊断说明：未检出显著故障特征，带通后信号峭度处于正常范围。\n"
           "建议措施：\n"
           "1. 按常规周期继续监测；\n"
           "2. 记录本次结果作为基线；\n"
           "3. 关注峭度与特征频率幅值的趋势变化。\n"
           "备件建议：无。\n"
           "风险提示：本方法对滚动体早期故障与复合故障的检出能力有限，"
           "正常结论不等于绝对无故障。";
}

/* ================= 场景描述解析 ================= */

/* 从自然语言描述里提取转速，例如 "转速1750"、"1750rpm"、"1750转/分" */
static int parse_rpm_from_desc(const char *desc, double *rpm)
{
    int i;
    for (i = 0; desc[i] != '\0'; i++) {
        if (desc[i] >= '0' && desc[i] <= '9') {
            double v = 0.0;
            int j = i;
            int digits = 0;
            while (desc[j] >= '0' && desc[j] <= '9') {
                v = v * 10.0 + (desc[j] - '0');
                j++;
                digits++;
            }
            if (desc[j] == '.' && desc[j + 1] >= '0' && desc[j + 1] <= '9') {
                double frac = 0.0, base = 0.1;
                j++;
                while (desc[j] >= '0' && desc[j] <= '9') {
                    frac += (desc[j] - '0') * base;
                    base /= 10.0;
                    j++;
                }
                v += frac;
            }
            /* 合理转速范围: 300 ~ 6000 rpm */
            if (digits >= 3 && v >= 300.0 && v <= 6000.0) {
                *rpm = v;
                return 1;
            }
            i = j - 1;
        }
    }
    return 0;
}

/* ================= HTML 报告 ================= */

static void html_escape(FILE *fp, const char *s)
{
    for (; *s; s++) {
        switch (*s) {
        case '<': fputs("&lt;", fp); break;
        case '>': fputs("&gt;", fp); break;
        case '&': fputs("&amp;", fp); break;
        case '"': fputs("&quot;", fp); break;
        default:  fputc(*s, fp);
        }
    }
}

/* 把多行文本写成 HTML 段落 */
static void html_paragraphs(FILE *fp, const char *s)
{
    const char *p = s;
    while (*p) {
        const char *nl = strchr(p, '\n');
        size_t len = (nl != NULL) ? (size_t)(nl - p) : strlen(p);
        char line[2048];

        if (len >= sizeof(line))
            len = sizeof(line) - 1;
        memcpy(line, p, len);
        line[len] = '\0';

        if (len > 0) {
            fputs("<p>", fp);
            html_escape(fp, line);
            fputs("</p>\n", fp);
        }
        if (nl == NULL)
            break;
        p = nl + 1;
    }
}

static void write_svg_spectrum(FILE *fp, const double *env, int n, double fs,
                               double fr, const result_t *res)
{
    const double W = 920.0, H = 380.0;
    (void)fr;
    const double ml = 62.0, mr = 20.0, mt = 28.0, mb = 48.0;
    const double pw = W - ml - mr;
    const double ph = H - mt - mb;
    double fmax = 1200.0;
    int i, col;
    double ymin, ymax;
    double *colmax;
    int ncol = (int)pw;

    if (fmax > fs / 2.0)
        fmax = fs / 2.0;

    colmax = (double *)calloc((size_t)ncol, sizeof(double));
    if (colmax == NULL)
        return;

    for (i = 0; i < n / 2; i++) {
        double f = i * fs / n;
        int c;
        if (f > fmax)
            break;
        c = (int)(f / fmax * (ncol - 1));
        if (c < 0) c = 0;
        if (c >= ncol) c = ncol - 1;
        if (env[i] > colmax[c])
            colmax[c] = env[i];
    }

    ymin = 1e30;
    ymax = 0.0;
    for (col = 0; col < ncol; col++) {
        if (colmax[col] > 0.0 && colmax[col] < ymin)
            ymin = colmax[col];
        if (colmax[col] > ymax)
            ymax = colmax[col];
    }
    if (ymin <= 0.0 || ymin > ymax)
        ymin = 1e-12;
    if (ymax <= ymin)
        ymax = ymin * 10.0;

    fprintf(fp, "<svg width=\"%.0f\" height=\"%.0f\" viewBox=\"0 0 %.0f %.0f\" "
                "xmlns=\"http://www.w3.org/2000/svg\" role=\"img\">\n", W, H, W, H);
    fprintf(fp, "<title>包络谱</title>\n");
    fprintf(fp, "<rect x=\"0\" y=\"0\" width=\"%.0f\" height=\"%.0f\" fill=\"#ffffff\"/>\n", W, H);
    fprintf(fp, "<rect x=\"%.0f\" y=\"%.0f\" width=\"%.0f\" height=\"%.0f\" "
                "fill=\"#fafafa\" stroke=\"#d0d0d0\" stroke-width=\"1\"/>\n",
            ml, mt, pw, ph);

    /* 纵轴刻度(对数) */
    {
        double lo = log10(ymin), hi = log10(ymax);
        int t;
        for (t = (int)floor(lo); t <= (int)ceil(hi); t++) {
            double v = pow(10.0, t);
            double y;
            if (v < ymin || v > ymax)
                continue;
            y = mt + ph - (log10(v) - lo) / (hi - lo) * ph;
            fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" "
                        "stroke=\"#eeeeee\" stroke-width=\"1\"/>\n",
                    ml, y, ml + pw, y);
            fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"10\" fill=\"#666\" "
                        "text-anchor=\"end\">%.0e</text>\n", ml - 6.0, y + 3.0, v);
        }
    }

    /* 横轴刻度 */
    {
        double step = 100.0;
        double f;
        for (f = 0.0; f <= fmax + 0.01; f += step) {
            double x = ml + f / fmax * pw;
            fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" "
                        "stroke=\"#eeeeee\" stroke-width=\"1\"/>\n",
                    x, mt, x, mt + ph);
            fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"10\" fill=\"#666\" "
                        "text-anchor=\"middle\">%.0f</text>\n", x, mt + ph + 14.0, f);
        }
    }

    /* 频谱曲线 */
    {
        double lo = log10(ymin), hi = log10(ymax);
        int started = 0;
        fprintf(fp, "<polyline fill=\"none\" stroke=\"#2f6fb5\" stroke-width=\"1\" points=\"");
        for (col = 0; col < ncol; col++) {
            double v = colmax[col];
            double x = ml + (double)col;
            double y;
            if (v <= 0.0)
                v = ymin;
            if (v < ymin) v = ymin;
            if (v > ymax) v = ymax;
            y = mt + ph - (log10(v) - lo) / (hi - lo) * ph;
            fprintf(fp, "%s%.1f,%.1f", started ? " " : "", x, y);
            started = 1;
        }
        fprintf(fp, "\"/>\n");
    }

    /* 故障特征频率标线 */
    {
        static const char *colors[4] = { "#c0392b", "#e67e22", "#27ae60", "#8e44ad" };
        int k;
        for (k = 0; k < 4; k++) {
            double f1 = res[k].f1;
            double x;
            int h;
            if (f1 > fmax)
                continue;
            x = ml + f1 / fmax * pw;
            fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" "
                        "stroke=\"%s\" stroke-width=\"1\" stroke-dasharray=\"4,3\"/>\n",
                    x, mt, x, mt + ph, colors[k]);
            fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"10\" fill=\"%s\" "
                        "text-anchor=\"middle\">%s %.1f</text>\n",
                    x, mt - 8.0, colors[k], res[k].abbr, f1);
            /* 2、3 次谐波用浅色短标线 */
            for (h = 2; h <= 3; h++) {
                double fh = f1 * h;
                double xh;
                if (fh > fmax)
                    break;
                xh = ml + fh / fmax * pw;
                fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" "
                            "stroke=\"%s\" stroke-width=\"0.6\" stroke-dasharray=\"2,3\" "
                            "opacity=\"0.5\"/>\n",
                        xh, mt, xh, mt + ph, colors[k]);
            }
        }
    }

    fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\" fill=\"#333\" "
                "text-anchor=\"middle\">频率 (Hz)</text>\n", ml + pw / 2.0, H - 8.0);
    fprintf(fp, "<text x=\"14\" y=\"%.1f\" font-size=\"11\" fill=\"#333\" "
                "text-anchor=\"middle\" transform=\"rotate(-90 14 %.1f)\">幅值 (对数)</text>\n",
            mt + ph / 2.0, mt + ph / 2.0);
    fprintf(fp, "</svg>\n");

    free(colmax);
}

static void write_html_report(const char *path, const char *datafile,
                              const char *desc, double fs, double rpm,
                              double f_lo, double f_hi, int nsamples,
                              const double *env, const result_t *res,
                              double med, double kurt,
                              const char *verdict, const char *advice,
                              const char *advice_source)
{
    FILE *fp = fopen(path, "w");
    int i, best;
    const char *v2;
    time_t now = time(NULL);
    char tbuf[64];
    struct tm *tmv = localtime(&now);

    if (fp == NULL) {
        printf("[ERROR] cannot write %s\n", path);
        return;
    }
    if (tmv != NULL)
        strftime(tbuf, sizeof(tbuf), "%Y-%m-%d %H:%M:%S", tmv);
    else
        snprintf(tbuf, sizeof(tbuf), "-");

    best = verdict_of(res, kurt, &v2);
    (void)v2;

    fprintf(fp, "<!DOCTYPE html>\n<html lang=\"zh-CN\">\n<head>\n");
    fprintf(fp, "<meta charset=\"utf-8\">\n");
    fprintf(fp, "<title>电机轴承故障诊断报告</title>\n");
    fprintf(fp, "<style>\n");
    fprintf(fp, "body{font-family:-apple-system,\"Segoe UI\",\"Microsoft YaHei\",sans-serif;"
                "max-width:980px;margin:0 auto;padding:32px 24px;color:#222;line-height:1.6}\n");
    fprintf(fp, "h1{font-size:22px;font-weight:500;margin:0 0 4px}\n");
    fprintf(fp, "h2{font-size:16px;font-weight:500;margin:28px 0 10px;"
                "padding-bottom:6px;border-bottom:1px solid #e0e0e0}\n");
    fprintf(fp, ".meta{color:#666;font-size:13px;margin-bottom:20px}\n");
    fprintf(fp, ".verdict{padding:14px 16px;border-radius:8px;margin:16px 0;font-size:15px}\n");
    fprintf(fp, ".ok{background:#eef7ee;border:1px solid #b8ddb8}\n");
    fprintf(fp, ".warn{background:#fff6e5;border:1px solid #f0d090}\n");
    fprintf(fp, ".bad{background:#fdeeed;border:1px solid #f0b0ac}\n");
    fprintf(fp, "table{border-collapse:collapse;width:100%%;font-size:13px}\n");
    fprintf(fp, "th,td{border:1px solid #e0e0e0;padding:7px 9px;text-align:right}\n");
    fprintf(fp, "th{background:#f5f5f5;font-weight:500}\n");
    fprintf(fp, "td:first-child,th:first-child{text-align:left}\n");
    fprintf(fp, "p{margin:6px 0}\n");
    fprintf(fp, ".note{color:#666;font-size:12px}\n");
    fprintf(fp, "</style>\n</head>\n<body>\n");

    fprintf(fp, "<h1>电机轴承故障诊断报告</h1>\n");
    fprintf(fp, "<div class=\"meta\">生成时间 %s ｜ 数据文件 %s ｜ 采样率 %.0f Hz ｜ "
                "转速 %.0f rpm ｜ 分析点数 %d ｜ 带通 %.0f–%.0f Hz</div>\n",
            tbuf, datafile, fs, rpm, nsamples, f_lo, f_hi);

    if (desc != NULL && *desc != '\0') {
        fprintf(fp, "<h2>场景描述</h2>\n<p>");
        html_escape(fp, desc);
        fprintf(fp, "</p>\n");
    }

    /* 结论 */
    fprintf(fp, "<h2>诊断结论</h2>\n");
    if (strcmp(verdict, "normal") == 0) {
        fprintf(fp, "<div class=\"verdict ok\"><b>正常</b>：未检出显著故障特征。"
                    "带通后信号峭度 %.2f，处于正常范围。</div>\n", kurt);
    } else if (strcmp(verdict, "abnormal-unmatched") == 0) {
        fprintf(fp, "<div class=\"verdict warn\"><b>检出冲击性异常，但未匹配到典型故障频率</b>："
                    "峭度 %.2f 显著偏高（正常约 3），提示存在冲击性故障，"
                    "可能是滚动体早期故障或复合故障，建议人工复核。</div>\n", kurt);
    } else {
        fprintf(fp, "<div class=\"verdict bad\"><b>%s 故障</b>（%s = %.2f Hz）｜ "
                    "显著性 %.1f%% ｜ 严重等级 %s ｜ 峭度 %.2f</div>\n",
                g_faults[best].name, g_faults[best].abbr, res[best].f1,
                res[best].sig, severity_of(res[best].score, res[best].sig), kurt);
    }

    /* 指标表 */
    fprintf(fp, "<h2>故障特征频率匹配</h2>\n<table>\n");
    fprintf(fp, "<tr><th>故障类型</th><th>特征频率</th><th>理论值 (Hz)</th>"
                "<th>1次谐波</th><th>2次谐波</th><th>3次谐波</th>"
                "<th>信噪比中位数</th><th>显著性</th></tr>\n");
    for (i = 0; i < 4; i++) {
        fprintf(fp, "<tr><td>%s%s</td><td>%s</td><td>%.2f</td>"
                    "<td>%.5f</td><td>%.5f</td><td>%.5f</td>"
                    "<td>%.1f</td><td>%.1f%%</td></tr>\n",
                g_faults[i].name,
                (i == 3 && !g_use_cage) ? "（仅参考）" : "",
                g_faults[i].abbr, res[i].f1,
                res[i].h[0], res[i].h[1], res[i].h[2],
                res[i].score, res[i].sig);
    }
    fprintf(fp, "</table>\n");
    fprintf(fp, "<p class=\"note\">信噪比 = 谐波处峰值 ÷ 该处局部噪声中位数，"
                "取 1–%d 次谐波的中位数；显著性 = 该得分在同文件 %d 个伪特征频率"
                "零分布中的百分位。噪声基线（全局中位数）= %.6f。</p>\n",
            KMAX, NFAKE, med);

    /* 包络谱图 */
    fprintf(fp, "<h2>包络谱</h2>\n");
    fprintf(fp, "<p class=\"note\">虚线为四类故障的理论特征频率，浅色短虚线为 2、3 次谐波。"
                "纵轴为对数刻度。</p>\n");
    write_svg_spectrum(fp, env, nsamples, fs, rpm / 60.0, res);
    fprintf(fp, "<p class=\"note\">注：谱图数据在生成报告时写入，见同目录 envelope_spectrum.csv。</p>\n");

    /* 检修建议 */
    fprintf(fp, "<h2>检修建议</h2>\n");
    fprintf(fp, "<p class=\"note\">来源：%s</p>\n", advice_source);
    html_paragraphs(fp, advice);

    /* 方法与局限 */
    fprintf(fp, "<h2>方法与局限</h2>\n");
    fprintf(fp, "<p>方法：频域带通（%.0f–%.0f Hz）→ Hilbert 变换构造解析信号 → 取包络 → "
                "对包络再做一次 FFT 得包络谱 → 在包络谱上做 1–%d 次谐波梳状匹配，"
                "噪声基线取谐波附近的局部中位数，显著性用同文件零分布标定。</p>\n",
            f_lo, f_hi, KMAX);
    fprintf(fp, "<p>局限：</p>\n");
    fprintf(fp, "<p>1. 保持架故障无公开数据验证，默认只输出参考值，不参与判别；</p>\n");
    fprintf(fp, "<p>2. 滚动体故障的包络谱特征弱，在公开基准数据上未能稳定检出，"
                "检出时以「冲击性异常但未匹配典型频率」的形式提示；</p>\n");
    fprintf(fp, "<p>3. 故障特征频率系数按 6205 轴承取值，换轴承型号需重新核对；</p>\n");
    fprintf(fp, "<p>4. 本报告基于公开基准数据的验证结果，不等同于现场工况结论，"
                "实际检修须结合现场规程与人工复核。</p>\n");

    fprintf(fp, "</body>\n</html>\n");
    fclose(fp);
    printf("[INFO] HTML report written to %s\n", path);
}

/* ================= 参数解析 ================= */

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

/* ================= 自测 ================= */

static int run_selftest(void)
{
    const char *names[5] = { "none", "outer", "inner", "ball", "cage" };
    const char *expect[5] = { "normal", "outer race", "inner race",
                              "ball", "cage" };
    double fs = 12000.0, rpm = 1797.0, fr = rpm / 60.0;
    int n = 65536, i, pass = 0;
    double *sig = (double *)malloc(sizeof(double) * (size_t)n);
    double *env = (double *)malloc(sizeof(double) * (size_t)(n / 2));

    if (sig == NULL || env == NULL) {
        printf("[ERROR] malloc failed\n");
        free(sig);
        free(env);
        return 1;
    }

    for (i = 0; i < 5; i++) {
        double f_fault = 0.0, am = 0.0, kurt = 0.0, med = 0.0;
        result_t res[4];
        const char *verdict;
        int ok;

        if (i == 1) f_fault = g_faults[0].coef * fr;
        if (i == 2) { f_fault = g_faults[1].coef * fr; am = 0.6; }
        if (i == 3) f_fault = g_faults[2].coef * fr;
        if (i == 4) f_fault = g_faults[3].coef * fr;

        g_use_cage = (i == 4);
        srand(20261208 + i);
        synth_signal(sig, n, fs, fr, f_fault, am, 0.15);

        if (envelope_spectrum(sig, n, fs, 2000.0, 5000.0, env, &kurt) != 0) {
            printf("[ERROR] envelope spectrum failed\n");
            continue;
        }
        diagnose(env, n, fs, fr, res, &med, g_debug);
        print_report(res, med, fr, kurt, names[i]);
        verdict_of(res, kurt, &verdict);

        ok = (strcmp(verdict, expect[i]) == 0);
        printf("  [self-test] expected=%s got=%s result=%s\n",
               expect[i], verdict, ok ? "PASS" : "FAIL");
        pass += ok;
    }

    g_use_cage = 0;
    printf("\n[SUMMARY] %d / 5 synthetic cases correct\n", pass);
    free(sig);
    free(env);
    return (pass == 5) ? 0 : 1;
}

/* 自测大模型返回解析(不发起网络请求) */
static int run_selftest_api(void)
{
    const char *sample =
        "{\"id\":\"x\",\"choices\":[{\"index\":0,\"message\":{\"role\":\"assistant\","
        "\"content\":\"\\u8bca\\u65ad\\u7ed3\\u8bba\\uff1a\\u5916\\u5708\\u6545\\u969c\\n"
        "1. \\u505c\\u673a\\u65ad\\u7535\\n2. \\\"\\u68c0\\u67e5\\u6eda\\u9053\\\"\"}}],"
        "\"usage\":{\"total_tokens\":42}}";
    char out[4096];

    if (extract_content(sample, out, sizeof(out)) != 0) {
        printf("[FAIL] extract_content failed\n");
        return 1;
    }
    printf("[parse result]\n%s\n", out);
    printf("[expected] 诊断结论：外圈故障 / 1. 停机断电 / 2. \"检查滚道\"\n");
    return 0;
}

/* ================= 主流程 ================= */

int main(int argc, char *argv[])
{
    double fs = 12000.0;
    double rpm = 0.0;
    double rpm_explicit = 0.0;
    double f_lo = 2000.0, f_hi = 5000.0;
    double force_n = 0.0;
    double noise = 0.15;
    double dbg = 0.0, cg = 0.0;
    const char *band = arg_str(argc, argv, "--band");
    const char *desc = arg_str(argc, argv, "--desc");
    const char *outpath = arg_str(argc, argv, "--out");
    const char *infile = NULL;
    double *sig, *env;
    result_t res[4];
    double med = 0.0, kurt = 0.0, fr;
    const char *verdict;
    int i, n, best;
    char advice[8192];
    char prompt[4096];
    char sysprompt[1024];
    const char *advice_source;

    if (argc >= 2 && strcmp(argv[1], "--selftest") == 0)
        return run_selftest();
    if (argc >= 2 && strcmp(argv[1], "--selftest-api") == 0)
        return run_selftest_api();

    arg_double(argc, argv, "--fs", &fs);
    arg_double(argc, argv, "--rpm", &rpm_explicit);
    arg_double(argc, argv, "--n", &force_n);
    arg_double(argc, argv, "--noise", &noise);
    arg_double(argc, argv, "--debug", &dbg);
    arg_double(argc, argv, "--cage", &cg);
    g_debug = (int)dbg;
    g_use_cage = (int)cg;
    (void)noise;

    if (band != NULL && sscanf(band, "%lf,%lf", &f_lo, &f_hi) != 2) {
        printf("[ERROR] bad --band format, use lo,hi (e.g. 2000,5000)\n");
        return 1;
    }

    for (i = 1; i < argc; i++) {
        static const char *opts[] = { "--fs", "--rpm", "--band", "--n", "--noise",
                                      "--debug", "--cage", "--desc", "--out", NULL };
        int k, is_opt = 0;
        for (k = 0; opts[k] != NULL; k++) {
            if (strcmp(argv[i], opts[k]) == 0) {
                is_opt = 1;
                i++;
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

    if (infile == NULL) {
        printf("usage:\n");
        printf("  motor_agent.exe <data.txt> [--rpm N] [--desc \"场景描述\"] [--out report.html]\n");
        printf("  motor_agent.exe --selftest\n");
        printf("  motor_agent.exe --selftest-api\n");
        return 1;
    }

    if (desc == NULL)
        desc = "矿用输送机主电机驱动端轴承";

    /* 转速: 命令行优先，其次从场景描述里提取，最后用默认 1797 */
    if (rpm_explicit > 0.0) {
        rpm = rpm_explicit;
    } else if (parse_rpm_from_desc(desc, &rpm)) {
        printf("[INFO] rpm extracted from description: %.0f\n", rpm);
    } else {
        rpm = 1797.0;
        printf("[INFO] rpm not specified, using default %.0f\n", rpm);
    }
    fr = rpm / 60.0;

    printf("[INFO] fs=%.0f Hz  rpm=%.0f  fr=%.2f Hz  band=%.0f-%.0f Hz\n",
           fs, rpm, fr, f_lo, f_hi);
    printf("[INFO] scene: %s\n", desc);

    sig = (double *)malloc(sizeof(double) * MAXN);
    env = (double *)malloc(sizeof(double) * (MAXN / 2));
    if (sig == NULL || env == NULL) {
        printf("[ERROR] malloc failed\n");
        free(sig);
        free(env);
        return 1;
    }

    n = load_txt(infile, sig, MAXN);
    if (n < 0) {
        free(sig);
        free(env);
        return 1;
    }
    n = floor_pow2(n);
    if (force_n > 0 && force_n <= n)
        n = (int)force_n;
    printf("[INFO] file=%s  using %d samples\n", infile, n);

    if (envelope_spectrum(sig, n, fs, f_lo, f_hi, env, &kurt) != 0) {
        printf("[ERROR] envelope spectrum failed\n");
        free(sig);
        free(env);
        return 1;
    }

    diagnose(env, n, fs, fr, res, &med, g_debug);
    print_report(res, med, fr, kurt, infile);
    best = verdict_of(res, kurt, &verdict);

    /* 导出包络谱 */
    {
        FILE *fp = fopen("envelope_spectrum.csv", "w");
        if (fp != NULL) {
            fprintf(fp, "freq_hz,amplitude\n");
            for (i = 0; i < n / 2; i++)
                fprintf(fp, "%.3f,%.8f\n", i * fs / n, env[i]);
            fclose(fp);
        }
    }

    printf("SUMMARY file=%s verdict=%s score=%.1f sig=%.1f kurt=%.2f\n",
           infile, verdict, res[best].score, res[best].sig, kurt);

    /* ---- 检修建议: 优先大模型，失败则用内置知识库 ---- */
    snprintf(sysprompt, sizeof(sysprompt),
             "你是矿山机电设备故障诊断与检修专家。请根据振动信号诊断结果，"
             "给出故障机理判断、标准化检修步骤、备件建议和风险提示。"
             "要求：条理清晰，分点陈述，总字数 300 到 500 字，"
             "内容要具体可执行，不要空泛套话。");

    snprintf(prompt, sizeof(prompt),
             "设备场景：%s\n"
             "电机转速：%.0f rpm（转频 %.2f Hz）\n"
             "采样率：%.0f Hz，分析点数：%d，带通范围：%.0f–%.0f Hz\n"
             "诊断结论：%s\n"
             "特征频率匹配结果（信噪比中位数 / 显著性）：\n"
             "  外圈 BPFO %.2f Hz：%.1f / %.1f%%\n"
             "  内圈 BPFI %.2f Hz：%.1f / %.1f%%\n"
             "  滚动体 BSF %.2f Hz：%.1f / %.1f%%\n"
             "  保持架 FTF %.2f Hz：%.1f / %.1f%%（仅参考）\n"
             "带通后信号峭度：%.2f（正常约 3）\n"
             "请给出检修建议。",
             desc, rpm, fr, fs, n, f_lo, f_hi, verdict,
             res[0].f1, res[0].score, res[0].sig,
             res[1].f1, res[1].score, res[1].sig,
             res[2].f1, res[2].score, res[2].sig,
             res[3].f1, res[3].score, res[3].sig,
             kurt);

    advice[0] = '\0';
    if (call_llm(sysprompt, prompt, advice, sizeof(advice)) == 0 && advice[0] != '\0') {
        advice_source = "大模型生成（API 调用成功）";
        printf("[INFO] maintenance advice generated by LLM\n");
    } else {
        snprintf(advice, sizeof(advice), "%s", kb_lookup(verdict));
        advice_source = "内置知识库（未配置 API_KEY 或调用失败）";
        printf("[INFO] maintenance advice from built-in knowledge base\n");
    }

    /* ---- HTML 报告 ---- */
    if (outpath == NULL)
        outpath = "report.html";

    write_html_report(outpath, infile, desc, fs, rpm, f_lo, f_hi, n,
                      env, res, med, kurt, verdict, advice, advice_source);

    free(sig);
    free(env);
    return 0;
}
