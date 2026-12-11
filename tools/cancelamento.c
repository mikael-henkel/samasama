/*
 * Cancelamento extremo: y = (√2 − 1)^k · 2^m, m = ⌊k·log2(1 + √2)⌋, fica
 * perto de 1, mas é a − b·√2 com a e b de ~2,5·k bits que quase se anulam.
 * Arredondar exige ~2,5·k bits de precisão. Usa só a API comum às duas
 * versões: compile contra cada biblioteca e compare.
 */
#define _POSIX_C_SOURCE 199309L
#include <math.h>
#include <stdio.h>
#include <time.h>
#include "snam/snam.h"

static double now_ms(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec * 1e3 + (double)t.tv_nsec * 1e-6;
}

int main(void) {
    snam_set_limits((snam_limits){0, 0});
    const long ks[] = {100, 1000, 5000, 10000, 12000, 13000, 15000, 20000, 30000};
    snam_num x, one, r, two;
    snam_num_init(&x); snam_num_init(&one); snam_num_init(&r); snam_num_init(&two);
    snam_num_set_sqrt2(&x);
    snam_num_set_si(&one, 1);
    snam_num_sub(&x, &x, &one);
    for (size_t i = 0; i < sizeof ks / sizeof *ks; i++) {
        snam_num_pow_si(&r, &x, ks[i]);
        snam_num_set_si(&two, 2);
        snam_num_pow_si(&two, &two, (long)floor((double)ks[i] * 1.2715533631889809));
        snam_num_mul(&r, &r, &two);
        double d = -1;
        const double t0 = now_ms();
        snam_status s = snam_num_to_double(&d, &r);
        const double t1 = now_ms();
        printf("k=%6ld  %-28s %-22a %9.2f ms\n", ks[i], snam_status_str(s), d, t1 - t0);
    }
    snam_num_clear(&x); snam_num_clear(&one); snam_num_clear(&r); snam_num_clear(&two);
    return 0;
}
