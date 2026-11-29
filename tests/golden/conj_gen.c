/* Gerado pelo SNAM. Não edite.
 * Compile com contração de FP desligada (-ffp-contract=off no GCC/Clang,
 * /fp:precise no MSVC): o GCC usa -ffp-contract=fast por padrão e
 * mudaria os arredondamentos. FMA explícita usa fma() de <math.h>. */

void snam_conj(const double *restrict in, double *restrict out)
{
    const double t0 = in[0];
    const double t8 = 0x1.5555555555555p-2; /* 1/3 */
    const double t9 = t0 + t8;
    out[0] = t9;
}
