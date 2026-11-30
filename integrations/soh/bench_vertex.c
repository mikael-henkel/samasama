/*
 * Pipeline de vértices do Fast3D (Ship of Harkinian): float contra SNAM exato.
 *
 * Monta matrizes no estilo do Ocarina (perspectiva de 60°, near 10, far
 * 12800; câmera guLookAt multiplicada na projeção; matriz de cada objeto
 * carregada no modelview), converte para s15.16 como o jogo faz e transforma
 * vértices int16 pelos dois caminhos:
 *   float: o código do interpreter.cpp (k/65536.0f, MatrixMul, 4 produtos);
 *   SNAM:  snam_mtx.h, inteiros exatos e um arredondamento por coordenada.
 * Mede quantos vértices saem diferentes, o erro em pixels numa tela 4K, o
 * erro de profundidade em passos de um z-buffer de 24 bits e o tempo.
 */
#define _POSIX_C_SOURCE 199309L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "snam_mtx.h"

#define PI_D 3.14159265358979323846
#define NVTX 4096
#define NOBJ 512
#define SCREEN_W 3840.0
#define SCREEN_H 2160.0

static uint64_t rng = 0x9e3779b97f4a7c15ull;
static double urand(void) {
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return (double)(rng >> 11) * 0x1p-53;
}
static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

/* float → s15.16 como guMtxF2L / Matrix_ToMtx: trunca v·65536. */
static void to_fixed(int32_t k[4][4], double m[4][4]) {
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) k[i][j] = (int32_t)(m[i][j] * 65536.0);
}

/* guPerspectiveF (convenção linha-vetor do N64) */
static void perspective(double m[4][4], double fovy, double aspect, double n, double f) {
    const double c = 1.0 / tan(fovy * PI_D / 360.0);
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) m[i][j] = 0;
    m[0][0] = c / aspect;
    m[1][1] = c;
    m[2][2] = (n + f) / (n - f);
    m[2][3] = -1;
    m[3][2] = 2 * n * f / (n - f);
}

/* guLookAtF */
static void lookat(double m[4][4], const double eye[3], const double at[3]) {
    double z[3] = {eye[0] - at[0], eye[1] - at[1], eye[2] - at[2]};
    double len = sqrt(z[0] * z[0] + z[1] * z[1] + z[2] * z[2]);
    for (int i = 0; i < 3; i++) z[i] /= len;
    const double up[3] = {0, 1, 0};
    double x[3] = {up[1] * z[2] - up[2] * z[1], up[2] * z[0] - up[0] * z[2], up[0] * z[1] - up[1] * z[0]};
    len = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    for (int i = 0; i < 3; i++) x[i] /= len;
    const double y[3] = {z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0]};
    for (int i = 0; i < 3; i++) { m[i][0] = x[i]; m[i][1] = y[i]; m[i][2] = z[i]; m[i][3] = 0; }
    m[3][0] = -(eye[0] * x[0] + eye[1] * x[1] + eye[2] * x[2]);
    m[3][1] = -(eye[0] * y[0] + eye[1] * y[1] + eye[2] * y[2]);
    m[3][2] = -(eye[0] * z[0] + eye[1] * z[1] + eye[2] * z[2]);
    m[3][3] = 1;
}

/* objeto: escala s, rotação em Y por a, translação t */
static void model(double m[4][4], double s, double a, const double t[3]) {
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) m[i][j] = 0;
    m[0][0] = s * cos(a); m[0][2] = -s * sin(a);
    m[1][1] = s;
    m[2][0] = s * sin(a); m[2][2] = s * cos(a);
    m[3][0] = t[0]; m[3][1] = t[1]; m[3][2] = t[2]; m[3][3] = 1;
}

/* ===== caminho float: cópia do interpreter.cpp ===== */
static void f_from_fixed(float m[4][4], int32_t k[4][4]) {
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) m[i][j] = (float)k[i][j] / 65536.0f;
}
static void f_mul(float res[4][4], float a[4][4], float b[4][4]) {
    float t[4][4];
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            t[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j] + a[i][3] * b[3][j];
    memcpy(res, t, sizeof t);
}
static void f_vertex(float out[4], float m[4][4], const int16_t ob[3]) {
    for (int c = 0; c < 4; c++) out[c] = ob[0] * m[0][c] + ob[1] * m[1][c] + ob[2] * m[2][c] + m[3][c];
}

typedef struct { int32_t k[4][4]; } fixmtx;
static fixmtx proj_k, view_k, obj_k[NOBJ];
static int16_t vtx[NVTX][3];
static float outf[NVTX][4], oute[NVTX][4];

__attribute__((noinline)) static void run_float(int o) {
    float p[4][4], v[4][4], mv[4][4], mp[4][4];
    f_from_fixed(p, proj_k.k);
    f_from_fixed(v, view_k.k);
    f_mul(p, v, p);                       /* G_MTX_MUL | G_MTX_PROJECTION */
    f_from_fixed(mv, obj_k[o].k);         /* G_MTX_LOAD | G_MTX_MODELVIEW */
    f_mul(mp, mv, p);
    for (int i = 0; i < NVTX; i++) f_vertex(outf[i], mp, vtx[i]);
}
/* caminho genérico em int128, para conferir o caminho rápido em int64 */
static long g_fast_mismatch;
static void check_fast(const snam_mtx *m, float scale) {
    for (int i = 0; i < NVTX; i++)
        for (int c = 0; c < 4; c++) {
            const snam_mtx_i128 v = (snam_mtx_i128)vtx[i][0] * m->n[0][c] + (snam_mtx_i128)vtx[i][1] * m->n[1][c] +
                                    (snam_mtx_i128)vtx[i][2] * m->n[2][c] + m->n[3][c];
            const float want = (float)v * scale;
            g_fast_mismatch += memcmp(&want, &oute[i][c], sizeof want) != 0;
        }
}

__attribute__((noinline)) static int run_exact(int o) {
    snam_mtx p, v, mv, mp;
    memset(&mp, 0, sizeof mp);
    snam_mtx_from_fixed(&p, proj_k.k);
    snam_mtx_from_fixed(&v, view_k.k);
    snam_mtx_mul(&p, &v, &p);
    snam_mtx_from_fixed(&mv, obj_k[o].k);
    snam_mtx_mul(&mp, &mv, &p);
    if (!snam_mtx_vertex_ok(&mp)) return 0;
    const float scale = snam_mtx_scale(&mp);
    for (int i = 0; i < NVTX; i++) snam_mtx_vertex(oute[i], &mp, scale, vtx[i]);
    return 1;
}

/* Confere a conversão int128 → float contra uma divisão em long double. */
static int check_conversion(void) {
    int bad = 0;
    for (int it = 0; it < 1000000; it++) {
        const int b = 1 + (int)(urand() * 100);
        snam_mtx_i128 v = (snam_mtx_i128)(urand() * 0x1p53) << (b > 53 ? b - 53 : 0);
        v += (snam_mtx_i128)(urand() * 1024);
        if (urand() < 0.5) v = -v;
        const float got = (float)v;
        /* referência: corta em 64 bits de mantissa (long double) e arredonda para float
           só quando isso não cria dupla rotação: checa pelo intervalo */
        const long double ld = (long double)v;
        const float lo = nextafterf((float)ld, -INFINITY), hi = nextafterf((float)ld, INFINITY);
        const long double dl = fabsl((long double)lo - ld), dh = fabsl((long double)hi - ld), dg = fabsl((long double)got - ld);
        if (dg > dl || dg > dh) bad++;
    }
    return bad;
}

int main(void) {
    printf("conversão int128 → float: %d de 1000000 fora do mais próximo\n", check_conversion());
    double pm[4][4], vm[4][4], mm[4][4];
    perspective(pm, 60.0, 4.0 / 3.0, 10.0, 12800.0);
    to_fixed(proj_k.k, pm);

    for (int i = 0; i < NVTX; i++)
        for (int c = 0; c < 3; c++) vtx[i][c] = (int16_t)((urand() * 2 - 1) * 3000);

    long differ = 0, total = 0, inexact = 0;
    double max_px = 0, sum_px = 0, max_depth = 0;
    double t_float = 0, t_exact = 0;
    for (int scene = 0; scene < 8; scene++) {
        /* câmera em qualquer ponto do mapa (±8000), olhando para perto */
        const double eye[3] = {(urand() * 2 - 1) * 8000, urand() * 2000, (urand() * 2 - 1) * 8000};
        const double at[3] = {eye[0] + (urand() * 2 - 1) * 500, eye[1] - urand() * 200, eye[2] + (urand() * 2 - 1) * 500};
        lookat(vm, eye, at);
        to_fixed(view_k.k, vm);
        for (int o = 0; o < NOBJ; o++) {
            /* objeto a até 3000 unidades na frente da câmera, escala de ator */
            const double d = 50 + urand() * 3000;
            const double t[3] = {eye[0] + (at[0] - eye[0]) * d / 500 + (urand() * 2 - 1) * 300,
                                 eye[1] + (urand() * 2 - 1) * 300,
                                 eye[2] + (at[2] - eye[2]) * d / 500 + (urand() * 2 - 1) * 300};
            const double s = urand() < 0.5 ? 0.01 : 0.1 + urand();
            model(mm, s, urand() * 2 * PI_D, t);
            to_fixed(obj_k[o].k, mm);
        }
        for (int o = 0; o < NOBJ; o++) {
            double t0 = now_ns();
            run_float(o);
            double t1 = now_ns();
            int ok = run_exact(o);
            double t2 = now_ns();
            if (ok && o % 64 == 0) {
                snam_mtx p, v, mv, mp;
                memset(&mp, 0, sizeof mp);
                snam_mtx_from_fixed(&p, proj_k.k);
                snam_mtx_from_fixed(&v, view_k.k);
                snam_mtx_mul(&p, &v, &p);
                snam_mtx_from_fixed(&mv, obj_k[o].k);
                snam_mtx_mul(&mp, &mv, &p);
                check_fast(&mp, snam_mtx_scale(&mp));
            }
            t_float += t1 - t0;
            t_exact += t2 - t1;
            if (!ok) { inexact++; continue; }
            for (int i = 0; i < NVTX; i++) {
                const float *f = outf[i], *e = oute[i];   /* float[4] → ponteiro, sem const em arranjo */
                total++;
                differ += memcmp(f, e, sizeof(float[4])) != 0;
                if (e[3] <= 1.0f) continue;       /* atrás ou colado na câmera */
                const double xe = (double)e[0] / e[3], ye = (double)e[1] / e[3], ze = (double)e[2] / e[3];
                if (fabs(xe) > 1 || fabs(ye) > 1 || fabs(ze) > 1) continue;   /* fora da tela */
                const double xf = (double)f[0] / f[3], yf = (double)f[1] / f[3], zf = (double)f[2] / f[3];
                const double px = hypot((xf - xe) * SCREEN_W / 2, (yf - ye) * SCREEN_H / 2);
                const double dz = fabs(zf - ze) / 2 * 16777216.0;
                sum_px += px;
                if (px > max_px) max_px = px;
                if (dz > max_depth) max_depth = dz;
            }
        }
    }
    printf("vértices: %ld; diferentes entre float e exato: %ld (%.1f%%); objetos sem caminho exato: %ld\n",
           total, differ, 100.0 * (double)differ / (double)total, inexact);
    printf("erro do float na tela 4K: máximo %.4f px, médio %.6f px; profundidade: até %.1f passos de z-buffer de 24 bits\n",
           max_px, sum_px / (double)total, max_depth);
    printf("caminho rápido int64 contra int128: %ld diferenças\n", g_fast_mismatch);
    printf("tempo por vértice (matrizes incluídas): float %.2f ns, exato %.2f ns\n",
           t_float / (double)total, t_exact / (double)total);
    return 0;
}
