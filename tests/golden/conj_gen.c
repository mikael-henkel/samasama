/* Gerado pelo SNAM. Não edite.
 * Compile com contração de FP desligada (-ffp-contract=off no GCC/Clang,
 * /fp:precise no MSVC): o GCC usa -ffp-contract=fast por padrão e
 * mudaria os arredondamentos. FMA explícita usa fma() de <math.h>. */
#include <stddef.h>

static inline void snam_conj_one(const double *restrict in, double *restrict out)
{
    const double t0 = in[0];
    const double t8 = 0x1.5555555555555p-2; /* 1/3 */
    const double t9 = t0 + t8;
    out[0] = t9;
}

void snam_conj(const double *restrict in, double *restrict out)
{
    snam_conj_one(in, out);
}

void snam_conj_n(const double *restrict in, double *restrict out, size_t count)
{
    for (size_t i = 0; i < count; i++) snam_conj_one(in + i * 1, out + i * 1);
}
