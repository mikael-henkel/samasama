/*
 * A/B do código gerado contra a referência exata, no mesmo formato do
 * experimento antigo: x = n·2^-27, 2048 entradas, comparação bit a bit com o
 * f64 mais próximo do valor exato.
 */
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "snam/snam.h"
#include "check.h"

void snam_conj(const double *restrict in, double *restrict out);

int main(void) {
    snam_num x, r, third;
    snam_num_init(&x); snam_num_init(&r); snam_num_init(&third);
    snam_num_set_q(&third, 1, 3);
    mpq_t q;
    mpq_init(q);
    uint64_t lcg = 0x5eed;
    int same = 0, total = 2048;
    double maxulp = 0;
    for (int k = 0; k < total; k++) {
        lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
        int64_t n = (int64_t)(lcg >> 11) - (int64_t)(1ull << 52);  /* |n| < 2^53: x exato em f64 */
        double in = ldexp((double)n, -27), out;
        snam_conj(&in, &out);
        mpq_set_d(q, in);
        snam_num_set_mpq(&x, q);
        snam_num_add(&r, &x, &third);
        double ref;
        CHECK_OK(snam_num_to_double(&ref, &r));
        same += out == ref;
        double ulp = fabs(out - ref) / (nextafter(fabs(ref), INFINITY) - fabs(ref));
        if (ulp > maxulp) maxulp = ulp;
    }
    printf("conjugados f64 estrito: %d/%d bit a bit, erro máx %.2f ulp\n", same, total, maxulp);
    CHECK(maxulp <= 1.0);
    mpq_clear(q);
    snam_num_clear(&x); snam_num_clear(&r); snam_num_clear(&third);
    CHECK_DONE();
}
