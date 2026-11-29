/*
 * A/B do código gerado contra a referência exata, no formato do experimento
 * antigo: x = n·2^-27, y = x + 1/3 (depois de o IR eliminar o produto dos
 * conjugados), comparação bit a bit com o f64 mais próximo do valor exato.
 *
 *   strict  entrada double x = (double)n·2^-27, f64 estrito
 *   ratio   entrada int64 n, numerador inteiro e um único arredondamento
 *
 * Lote 1: 2048 n com |n| < 2^53 (x exato em double).
 * Lote 2: 8250 n "ampliados": 64 bits completos, extremos, potências de 2.
 */
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "snam/snam.h"
#include "check.h"

void snam_conj(const double *restrict in, double *restrict out);
void snam_conj_ratio(const int64_t *restrict in, double *restrict out);
void snam_conj_n(const double *restrict in, double *restrict out, size_t count);
void snam_conj_ratio_n(const int64_t *restrict in, double *restrict out, size_t count);

#define TOTAL2 8250
static int64_t b_n[TOTAL2];
static double b_x[TOTAL2], b_ys[TOTAL2], b_yr[TOTAL2], b_bs[TOTAL2], b_br[TOTAL2];

static uint64_t lcg = 0x5eed;
static uint64_t next(void) { return lcg = lcg * 6364136223846793005ull + 1442695040888963407ull; }

/* f64 mais próximo de (3n + 2^27) / (3·2^27), calculado com snam_num */
static double exact(int64_t n, snam_num *tmp, mpq_t q) {
    const uint64_t magnitude = n < 0 ? (uint64_t)0 - (uint64_t)n : (uint64_t)n;
    mpz_import(mpq_numref(q), 1, 1, sizeof magnitude, 0, 0, &magnitude);
    if (n < 0) mpz_neg(mpq_numref(q), mpq_numref(q));
    mpz_mul_ui(mpq_numref(q), mpq_numref(q), 3);
    mpz_add_ui(mpq_numref(q), mpq_numref(q), 1ul << 27);
    mpz_set_ui(mpq_denref(q), 3ul << 27);
    mpq_canonicalize(q);
    snam_num_set_mpq(tmp, q);
    double d;
    snam_num_to_double(&d, tmp);
    return d;
}

static double ulps(double got, double ref) {
    double u = nextafter(fabs(ref), INFINITY) - fabs(ref);
    return fabs(got - ref) / u;
}

int main(void) {
    snam_num t;
    snam_num_init(&t);
    mpq_t q;
    mpq_init(q);

    /* lote 1 */
    int s_same = 0, r_same = 0, total = 2048;
    double s_max = 0;
    for (int k = 0; k < total; k++) {
        int64_t n = (int64_t)(next() >> 11) - (int64_t)(1ull << 52);
        double x = ldexp((double)n, -27), ys, yr;
        snam_conj(&x, &ys);
        snam_conj_ratio(&n, &yr);
        double ref = exact(n, &t, q);
        s_same += ys == ref;
        r_same += yr == ref;
        s_max = fmax(s_max, ulps(ys, ref));
    }
    printf("lote 1 (|n| < 2^53): estrito %d/%d (máx %.2f ulp), racional %d/%d\n",
           s_same, total, s_max, r_same, total);
    CHECK(r_same == total);
    CHECK(s_max <= 1.0);

    /* lote 2 */
    int64_t ext[64];
    int ne = 0;
    ext[ne++] = 0; ext[ne++] = 1; ext[ne++] = -1;
    ext[ne++] = INT64_MAX; ext[ne++] = INT64_MIN;
    ext[ne++] = -INT64_MAX; ext[ne++] = INT64_MAX - 1;
    for (int b = 52; b <= 62; b++) {
        ext[ne++] = (int64_t)1 << b; ext[ne++] = ((int64_t)1 << b) + 1; ext[ne++] = -((int64_t)1 << b) - 1;
    }
    int total2 = TOTAL2, r2 = 0, s2 = 0;
    for (int k = 0; k < total2; k++) {
        int64_t n = k < ne ? ext[k] : (int64_t)(next() >> 1) * ((next() & 1) ? 1 : -1);
        if (k % 3 == 0 && k >= ne) n >>= (next() % 40);   /* espalha magnitudes */
        double x = ldexp((double)n, -27), ys, yr;
        snam_conj(&x, &ys);
        snam_conj_ratio(&n, &yr);
        double ref = exact(n, &t, q);
        r2 += yr == ref;
        s2 += ys == ref;
        b_n[k] = n; b_x[k] = x; b_ys[k] = ys; b_yr[k] = yr;
    }
    /* lote: o mesmo resultado, bit a bit, que a chamada por elemento */
    snam_conj_n(b_x, b_bs, TOTAL2);
    snam_conj_ratio_n(b_n, b_br, TOTAL2);
    CHECK(memcmp(b_bs, b_ys, sizeof b_ys) == 0);
    CHECK(memcmp(b_br, b_yr, sizeof b_yr) == 0);
    snam_conj_ratio_n(NULL, NULL, 0);
    for (size_t count = 1; count <= 7; count++) {
        double short_batch[8];
        for (size_t i = 0; i < 8; i++) short_batch[i] = 123.0;
        snam_conj_ratio_n(b_n, short_batch, count);
        CHECK(memcmp(short_batch, b_yr, count * sizeof *short_batch) == 0);
        for (size_t i = count; i < 8; i++) CHECK(short_batch[i] == 123.0);
    }
    printf("lote 2 (64 bits): estrito %d/%d, racional %d/%d\n", s2, total2, r2, total2);
    CHECK(r2 == total2);

    mpq_clear(q);
    snam_num_clear(&t);
    CHECK_DONE();
}
