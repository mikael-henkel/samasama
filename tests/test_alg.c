/* Código gerado no modo algébrico contra a referência exata da biblioteca:
 * todo double tem que sair igual, bit a bit (sinal do zero incluído), no
 * caminho normal e no caminho exato forçado (SNAM_RT_ALG_EXACT_ONLY). */
#include <math.h>
#include <string.h>
#include "snam/snam.h"
#include "check.h"
#include "alg_progs.h"

void snam_alg_rot(const int64_t *restrict in, double *restrict out);
void snam_alg_rot_n(const int64_t *restrict in, double *restrict out, size_t count);
void snam_alg_rot_x(const int64_t *restrict in, double *restrict out);
void snam_alg_rot_strict(const double *restrict in, double *restrict out);
void snam_alg_wide(const int64_t *restrict in, double *restrict out);
void snam_alg_wide_x(const int64_t *restrict in, double *restrict out);

static uint64_t rng = 0x9E3779B97F4A7C15ull;
static uint64_t rnd(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static int64_t rin(int64_t lim) { return (int64_t)(rnd() % (uint64_t)(2 * lim + 1)) - lim; }

static int same(double a, double b) { return memcmp(&a, &b, sizeof a) == 0; }

static void reference(const snam_ir *ir, const int64_t *in, unsigned nin, double *out, unsigned nout) {
    snam_num vi[2], vo[3];
    for (unsigned i = 0; i < nin; i++) { snam_num_init(&vi[i]); snam_num_set_si(&vi[i], in[i]); }
    for (unsigned k = 0; k < nout; k++) snam_num_init(&vo[k]);
    CHECK_OK(snam_ir_eval(ir, vi, vo));
    for (unsigned k = 0; k < nout; k++) { CHECK_OK(snam_num_to_double(&out[k], &vo[k])); snam_num_clear(&vo[k]); }
    for (unsigned i = 0; i < nin; i++) snam_num_clear(&vi[i]);
}

static long rot_strict_misses;

static void check_rot(const snam_ir *ir, int64_t i, int64_t j) {
    const int64_t in[2] = {i, j};
    double ref[2], a[2], x[2], st[2];
    const double din[2] = {(double)i, (double)j};
    reference(ir, in, 2, ref, 2);
    snam_alg_rot(in, a);
    snam_alg_rot_x(in, x);
    snam_alg_rot_strict(din, st);
    for (int k = 0; k < 2; k++) {
        if (!same(a[k], ref[k]) || !same(x[k], ref[k])) {
            fprintf(stderr, "rot(%lld, %lld)[%d]: alg=%a exato=%a ref=%a\n", (long long)i, (long long)j, k, a[k], x[k], ref[k]);
            check_failures++;
        }
        rot_strict_misses += !same(st[k], ref[k]);
    }
}

static void check_wide(const snam_ir *ir, int64_t v) {
    double ref[3], a[3], x[3];
    reference(ir, &v, 1, ref, 3);
    snam_alg_wide(&v, a);
    snam_alg_wide_x(&v, x);
    for (int k = 0; k < 3; k++)
        if (!same(a[k], ref[k]) || !same(x[k], ref[k])) {
            fprintf(stderr, "wide(%lld)[%d]: alg=%a exato=%a ref=%a\n", (long long)v, k, a[k], x[k], ref[k]);
            check_failures++;
        }
}

int main(void) {
    snam_ir rot, wide;
    snam_ir_init(&rot);
    snam_ir_init(&wide);
    alg_build_rot(&rot, 1);
    alg_build_wide(&wide, 1);

    const int64_t R = 1 << 20, W = 1 << 30;
    const int64_t edges[] = {0, 1, -1, 2, -2, 3, R - 1, -R + 1, R, -R};
    for (size_t a = 0; a < sizeof edges / sizeof *edges; a++)
        for (size_t b = 0; b < sizeof edges / sizeof *edges; b++) check_rot(&rot, edges[a], edges[b]);
    for (int n = 0; n < 20000; n++) check_rot(&rot, rin(R), rin(R));
    for (int n = 0; n < 2000; n++) check_rot(&rot, rin(40), rin(40));

    /* lote = escalar */
    int64_t bin[64];
    double bout[64], one[2];
    for (int n = 0; n < 64; n++) bin[n] = rin(R);
    snam_alg_rot_n(bin, bout, 32);
    for (int n = 0; n < 32; n++) {
        snam_alg_rot(bin + 2 * n, one);
        CHECK(same(one[0], bout[2 * n]) && same(one[1], bout[2 * n + 1]));
    }

    const int64_t wedges[] = {0, 1, -1, 2, -2, 3, 7, W, -W, W - 1, -W + 1, 46341, -46341};
    for (size_t a = 0; a < sizeof wedges / sizeof *wedges; a++) check_wide(&wide, wedges[a]);
    for (int n = 0; n < 5000; n++) check_wide(&wide, rin(W));
    for (int n = 0; n < 2000; n++) check_wide(&wide, rin(100));

    printf("rot: f64 estrito errou %ld de %d arredondamentos; o modo algébrico, 0\n",
           rot_strict_misses, 2 * (20000 + 2000 + 100));
    snam_ir_clear(&rot);
    snam_ir_clear(&wide);
    snam_free_cache();
    CHECK_DONE();
}
