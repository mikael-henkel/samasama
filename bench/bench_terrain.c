/*
 * Terreno em blocos: float32 convencional contra a grade exata do SNAM.
 *
 * O mundo é uma grade de 0,1 m (racional 1/10, que não é exato em binário)
 * dividida em blocos de 128×128 segmentos. A altura vem de um ruído de valor
 * com células de 3,2 m. O mesmo terreno é gerado de dois jeitos:
 *
 *  convencional: cada bloco calcula x = origem_do_bloco + i·0,1 em float32,
 *    amostra o ruído nessa coordenada e guarda xyz em float32 (12 bytes).
 *    Para desenhar, subtrai a câmera em float32.
 *  heightmap: a grade fica implícita e só a altura float32 é guardada
 *    (4 bytes), como nas engines com terreno por heightmap. A posição é
 *    reconstruída como origem_do_bloco + i·0,1 − câmera, em float32.
 *  exato: o vértice é o inteiro global I = bloco·128 + i, a grade fica
 *    implícita e só a altura é guardada, como inteiro exato (4 bytes). Para
 *    desenhar, (I − I_câmera)/10 é arredondado uma vez com snam_rt_q_to_f64.
 *
 * Mede memória, tempo de geração, tempo de preparo relativo à câmera,
 * rachaduras (vértices de borda que dois blocos vizinhos não geram iguais)
 * e o maior erro de posição e de altura contra o valor real.
 *
 *   bench_terrain [distância da origem em km]   (padrão: 0, 10 e 1000)
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "snam/rt.h"

enum { CHUNK = 128, SIDE = CHUNK + 1, CHUNKS = 16, CELL = 32 };
#define NVERT ((size_t)SIDE * SIDE * CHUNKS * CHUNKS)
#define SPACING_DEN 10          /* 1 unidade da grade = 1/10 m */
#define HEIGHT_DEN 262144.0     /* altura exata = soma/(256·1024) m */

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}
static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Valor de um canto de célula: hash do par de inteiros, em [-1024, 1024] (±4 m). */
static inline int32_t corner(int64_t cx, int64_t cz) {
    uint64_t h = (uint64_t)cx * 0x9e3779b97f4a7c15ull ^ (uint64_t)cz * 0xc2b2ae3d27d4eb4full;
    h ^= h >> 31; h *= 0xbf58476d1ce4e5b9ull; h ^= h >> 29;
    return (int32_t)(h % 2049) - 1024;
}
static inline int64_t floor_div(int64_t a, int64_t b) {
    int64_t q = a / b;
    return q - ((a % b != 0) & ((a < 0) != (b < 0)));
}

/* Ruído exato: soma bilinear em inteiros. Altura real = soma / 2^18 m. */
static inline int32_t noise_exact(int64_t I, int64_t J) {
    const int64_t cx = floor_div(I, CELL), cz = floor_div(J, CELL);
    const int32_t fx = (int32_t)(I - cx * CELL), fz = (int32_t)(J - cz * CELL);
    return corner(cx, cz) * (CELL - fx) * (CELL - fz) + corner(cx + 1, cz) * fx * (CELL - fz) +
           corner(cx, cz + 1) * (CELL - fx) * fz + corner(cx + 1, cz + 1) * fx * fz;
}

/* O mesmo ruído amostrado numa coordenada float32 em metros. */
static inline float noise_f32(float x, float z) {
    const float gx = x / 3.2f, gz = z / 3.2f;
    float flx = (float)(int64_t)gx, flz = (float)(int64_t)gz;
    if (flx > gx) flx -= 1.0f;
    if (flz > gz) flz -= 1.0f;
    const float fx = gx - flx, fz = gz - flz;
    const int64_t cx = (int64_t)flx, cz = (int64_t)flz;
    const float a = (float)corner(cx, cz), b = (float)corner(cx + 1, cz);
    const float c = (float)corner(cx, cz + 1), d = (float)corner(cx + 1, cz + 1);
    const float top = a + (b - a) * fx, bot = c + (d - c) * fx;
    return (top + (bot - top) * fz) * (1.0f / 256.0f);
}

typedef struct { float x, y, z; } v3f;

static int64_t W;          /* deslocamento do mundo, em unidades da grade */
static float Wf;           /* o mesmo em metros, float32 */
static int64_t Icam;       /* câmera no centro da área, em unidades da grade */
static float camf;

static size_t vid(int cx, int cz, int i, int j) {
    return ((size_t)(cz * CHUNKS + cx) * SIDE + (size_t)j) * SIDE + (size_t)i;
}

__attribute__((noinline)) static void gen_conv(v3f *out) {
    for (int cz = 0; cz < CHUNKS; cz++)
        for (int cx = 0; cx < CHUNKS; cx++) {
            const float ox = Wf + (float)(cx * CHUNK) * 0.1f, oz = Wf + (float)(cz * CHUNK) * 0.1f;
            for (int j = 0; j < SIDE; j++)
                for (int i = 0; i < SIDE; i++) {
                    const float x = ox + (float)i * 0.1f, z = oz + (float)j * 0.1f;
                    out[vid(cx, cz, i, j)] = (v3f){x, noise_f32(x, z), z};
                }
        }
}
__attribute__((noinline)) static void prep_conv(v3f *dst, const v3f *src) {
    for (size_t k = 0; k < NVERT; k++)
        dst[k] = (v3f){src[k].x - camf, src[k].y, src[k].z - camf};
}

__attribute__((noinline)) static void gen_hmap(float *out) {
    for (int cz = 0; cz < CHUNKS; cz++)
        for (int cx = 0; cx < CHUNKS; cx++) {
            const float ox = Wf + (float)(cx * CHUNK) * 0.1f, oz = Wf + (float)(cz * CHUNK) * 0.1f;
            for (int j = 0; j < SIDE; j++)
                for (int i = 0; i < SIDE; i++)
                    out[vid(cx, cz, i, j)] = noise_f32(ox + (float)i * 0.1f, oz + (float)j * 0.1f);
        }
}
__attribute__((noinline)) static void prep_hmap(v3f *dst, const float *h) {
    for (int cz = 0; cz < CHUNKS; cz++)
        for (int cx = 0; cx < CHUNKS; cx++) {
            const float ox = Wf + (float)(cx * CHUNK) * 0.1f, oz = Wf + (float)(cz * CHUNK) * 0.1f;
            for (int j = 0; j < SIDE; j++) {
                const size_t row = vid(cx, cz, 0, j);
                const float z = oz + (float)j * 0.1f - camf;
                for (int i = 0; i < SIDE; i++)
                    dst[row + (size_t)i] = (v3f){ox + (float)i * 0.1f - camf, h[row + (size_t)i], z};
            }
        }
}

__attribute__((noinline)) static void gen_exact(int32_t *out) {
    for (int cz = 0; cz < CHUNKS; cz++)
        for (int cx = 0; cx < CHUNKS; cx++)
            for (int j = 0; j < SIDE; j++)
                for (int i = 0; i < SIDE; i++)
                    out[vid(cx, cz, i, j)] = noise_exact(W + cx * CHUNK + i, W + cz * CHUNK + j);
}
/* Preparo para a GPU: posição relativa à câmera com um único arredondamento. */
__attribute__((noinline)) static void prep_exact(v3f *dst, const int32_t *h) {
    for (int cz = 0; cz < CHUNKS; cz++)
        for (int cx = 0; cx < CHUNKS; cx++) {
            const int64_t bx = W + cx * CHUNK - Icam, bz = W + cz * CHUNK - Icam;
            for (int j = 0; j < SIDE; j++) {
                const float z = (float)snam_rt_q_to_f64(bz + j, SPACING_DEN);
                const size_t row = vid(cx, cz, 0, j);
                for (int i = 0; i < SIDE; i++)
                    dst[row + (size_t)i] = (v3f){(float)snam_rt_q_to_f64(bx + i, SPACING_DEN),
                                                 (float)((double)h[row + (size_t)i] / HEIGHT_DEN), z};
            }
        }
}

typedef void (*fn)(void *, const void *);
static double median_ns(void (*run)(void *, const void *), void *a, const void *b) {
    double s[5];
    run(a, b);
    for (int r = 0; r < 5; r++) {
        const double t0 = now_ns();
        run(a, b);
        s[r] = (now_ns() - t0) / (double)NVERT;
    }
    qsort(s, 5, sizeof *s, cmpd);
    return s[2];
}
static void r_gen_conv(void *a, const void *b) { (void)b; gen_conv(a); }
static void r_prep_conv(void *a, const void *b) { prep_conv(a, b); }
static void r_gen_hmap(void *a, const void *b) { (void)b; gen_hmap(a); }
static void r_prep_hmap(void *a, const void *b) { prep_hmap(a, b); }
static void r_gen_exact(void *a, const void *b) { (void)b; gen_exact(a); }
static void r_prep_exact(void *a, const void *b) { prep_exact(a, b); }

/* Vértices de borda que o bloco vizinho gera com bits diferentes. */
static size_t cracks(const v3f *v) {
    size_t bad = 0;
    for (int cz = 0; cz < CHUNKS; cz++)
        for (int cx = 0; cx < CHUNKS; cx++)
            for (int t = 0; t < SIDE; t++) {
                if (cx + 1 < CHUNKS && memcmp(&v[vid(cx, cz, CHUNK, t)], &v[vid(cx + 1, cz, 0, t)], sizeof(v3f)))
                    bad++;
                if (cz + 1 < CHUNKS && memcmp(&v[vid(cx, cz, t, CHUNK)], &v[vid(cx, cz + 1, t, 0)], sizeof(v3f)))
                    bad++;
            }
    return bad;
}

/* Maior erro (m) da posição horizontal e da altura contra o valor real. */
static void errors(const v3f *v, double *pos, double *hgt) {
    *pos = 0; *hgt = 0;
    for (int cz = 0; cz < CHUNKS; cz++)
        for (int cx = 0; cx < CHUNKS; cx++)
            for (int j = 0; j < SIDE; j++)
                for (int i = 0; i < SIDE; i++) {
                    const int64_t I = W + cx * CHUNK + i, J = W + cz * CHUNK + j;
                    const v3f p = v[vid(cx, cz, i, j)];
                    const double ex = (double)(I - Icam) / SPACING_DEN, ez = (double)(J - Icam) / SPACING_DEN;
                    const double eh = (double)noise_exact(I, J) / HEIGHT_DEN;
                    double e = p.x - ex; if (e < 0) e = -e; if (e > *pos) *pos = e;
                    e = p.z - ez; if (e < 0) e = -e; if (e > *pos) *pos = e;
                    e = p.y - eh; if (e < 0) e = -e; if (e > *hgt) *hgt = e;
                }
}

static void run_at(double km, v3f *conv, v3f *draw, int32_t *hex, float *hmap) {
    W = (int64_t)(km * 1000.0 * SPACING_DEN);
    Wf = (float)(km * 1000.0);
    Icam = W + CHUNKS * CHUNK / 2;
    camf = (float)((double)Icam / SPACING_DEN);

    const double t_gc = median_ns(r_gen_conv, conv, NULL);
    const double t_pc = median_ns(r_prep_conv, draw, conv);
    const size_t crack_c = cracks(draw);
    double pos_c, hgt_c;
    errors(draw, &pos_c, &hgt_c);

    const double t_gh = median_ns(r_gen_hmap, hmap, NULL);
    const double t_ph = median_ns(r_prep_hmap, draw, hmap);
    const size_t crack_h = cracks(draw);
    double pos_h, hgt_h;
    errors(draw, &pos_h, &hgt_h);

    const double t_ge = median_ns(r_gen_exact, hex, NULL);
    const double t_pe = median_ns(r_prep_exact, draw, hex);
    const size_t crack_e = cracks(draw);
    double pos_e, hgt_e;
    errors(draw, &pos_e, &hgt_e);

    const double side_m = (double)(CHUNKS * CHUNK) / SPACING_DEN;
    printf("\n== %.0f km da origem (%zu vértices, área de %.1f m × %.1f m)\n", km, NVERT, side_m, side_m);
    printf("%-14s %12s %12s %12s %12s %14s %14s\n", "", "memória", "gerar", "preparar", "rachaduras",
           "erro posição", "erro altura");
    printf("%-14s %9.1f MB %9.2f ns %9.2f ns %12zu %12.3g m %12.3g m\n", "float32 xyz",
           (double)(NVERT * sizeof(v3f)) / 1e6, t_gc, t_pc, crack_c, pos_c, hgt_c);
    printf("%-14s %9.1f MB %9.2f ns %9.2f ns %12zu %12.3g m %12.3g m\n", "heightmap f32",
           (double)(NVERT * sizeof(float)) / 1e6, t_gh, t_ph, crack_h, pos_h, hgt_h);
    printf("%-14s %9.1f MB %9.2f ns %9.2f ns %12zu %12.3g m %12.3g m\n", "SNAM exato",
           (double)(NVERT * sizeof(int32_t)) / 1e6, t_ge, t_pe, crack_e, pos_e, hgt_e);
}

int main(int argc, char **argv) {
    v3f *conv = malloc(NVERT * sizeof *conv), *draw = malloc(NVERT * sizeof *draw);
    int32_t *hex = malloc(NVERT * sizeof *hex);
    float *hmap = malloc(NVERT * sizeof *hmap);
    if (!conv || !draw || !hex || !hmap) return 1;
    printf("terreno: %d×%d blocos de %d×%d segmentos, grade de 0,1 m; tempos em ns/vértice\n",
           CHUNKS, CHUNKS, CHUNK, CHUNK);
    if (argc > 1) {
        for (int a = 1; a < argc; a++) run_at(strtod(argv[a], NULL), conv, draw, hex, hmap);
    } else {
        const double kms[] = {0, 10, 1000};
        for (int k = 0; k < 3; k++) run_at(kms[k], conv, draw, hex, hmap);
    }
    free(conv); free(draw); free(hex); free(hmap);
    return 0;
}
