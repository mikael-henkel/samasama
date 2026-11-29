/*
 * Benchmark A/B da malha: aplicar o mapa afim em cada ponto (controle) vs.
 * transformar os três cantos e interpolar (SNAM). Mesma política de FP,
 * mesmo buffer reutilizado. Imprime a mediana de 7 amostras após aquecimento.
 *
 *   bench_mesh [nível]   (padrão 10)
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "snam/snam.h"

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

typedef struct { double a, b, c, d, tx, ty; } aff64;

static void control(snam_pt64 *out, const snam_pt64 c[3], const aff64 *T, unsigned level) {
    const uint64_t n = 1ull << level;
    const double inv = 1.0 / (double)n;
    uint64_t k = 0;
    for (uint64_t i = 0; i <= n; i++)
        for (uint64_t j = 0; j <= i; j++, k++) {
            double wa = (double)(n - i) * inv, wb = (double)(i - j) * inv, wc = (double)j * inv;
            double x = wa * c[0].x + wb * c[1].x + wc * c[2].x;
            double y = wa * c[0].y + wb * c[1].y + wc * c[2].y;
            out[k].x = T->a * x + T->b * y + T->tx;
            out[k].y = T->c * x + T->d * y + T->ty;
        }
}

static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

int main(int argc, char **argv) {
    unsigned level = argc > 1 ? (unsigned)atoi(argv[1]) : 10;
    uint64_t nv = snam_tri_vertex_count(level);
    snam_pt64 *buf = malloc(nv * sizeof *buf);
    if (!buf) return 1;
    const snam_pt64 c[3] = {{0, 0}, {1, 0}, {0.5, 0.8660254037844386}};
    const aff64 T = {0.5, -0.8660254037844386, 0.8660254037844386, 0.5, 1.0 / 3.0, 0};
    snam_pt64 tc[3];
    for (int k = 0; k < 3; k++) {
        tc[k].x = T.a * c[k].x + T.b * c[k].y + T.tx;
        tc[k].y = T.c * c[k].x + T.d * c[k].y + T.ty;
    }
    double s_ctl[7], s_snam[7];
    volatile double sink = 0;
    for (int w = 0; w < 2; w++) { control(buf, c, &T, level); snam_tri_vertices_f64(buf, tc, level); }
    for (int r = 0; r < 7; r++) {
        double t0 = now_ns();
        control(buf, c, &T, level);
        double t1 = now_ns();
        sink += buf[nv - 1].x;
        snam_tri_vertices_f64(buf, tc, level);
        double t2 = now_ns();
        sink += buf[nv - 1].x;
        s_ctl[r] = (t1 - t0) / (double)nv;
        s_snam[r] = (t2 - t1) / (double)nv;
    }
    qsort(s_ctl, 7, sizeof(double), cmpd);
    qsort(s_snam, 7, sizeof(double), cmpd);
    printf("nível %u, %llu vértices\n", level, (unsigned long long)nv);
    printf("controle (mapa por ponto): %.3f ns/vértice\n", s_ctl[3]);
    printf("SNAM (cantos + interpolação): %.3f ns/vértice\n", s_snam[3]);
    printf("razão: %.2fx\n", s_ctl[3] / s_snam[3]);
    (void)sink;
    free(buf);
    return 0;
}
