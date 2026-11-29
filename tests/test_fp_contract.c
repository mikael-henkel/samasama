/*
 * Detecta contração implícita de FP. Com a = 1 + 2^-27, a·a = 1 + 2^-26 + 2^-54.
 * Em dois passos, fl(a·a) perde o 2^-54 e  a·a − fl(a·a) dá 0.
 * Com FMA implícita, o resultado seria 2^-54.
 * O produto fica em outro arquivo (fp_probe.c) para o compilador não dobrar a conta.
 */
#include <float.h>
#include <math.h>
#include "check.h"
#include "snam/status.h"

double snam_probe_mul_add(double a, double b, double c);

int main(void) {
    CHECK(FLT_EVAL_METHOD == 0 || FLT_EVAL_METHOD == 16);
    volatile double a = 1.0 + 0x1p-27;
    double p = a * a;                              /* fl(a·a) = 1 + 2^-26 */
    double r = snam_probe_mul_add(a, a, -p);
    CHECK(r == 0.0);                               /* 2^-54 aqui = FMA implícita */
    CHECK(fma(a, a, -p) == 0x1p-54);               /* fma() explícito continua exato */
    CHECK_DONE();
}
