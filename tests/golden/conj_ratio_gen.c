/* Gerado pelo SNAM (modo racional). Não edite.
 * Cada t é um inteiro exato; o valor real do nó é t/D. Só a saída
 * arredonda, uma vez, com snam_rt_q_to_f64. */
#include <stddef.h>
#include <stdint.h>
#include "snam/rt.h"

static inline void snam_conj_ratio_one(const int64_t *restrict in, double *restrict out)
{
    const int64_t t0 = in[0];  /* D = 1, faixa [-9223372036854775807, 9223372036854775807] */
    const int64_t t2 = t0;  /* D = 134217728, faixa [-9223372036854775807, 9223372036854775807] */
    const snam_i128 t11 = (snam_i128)t2 * (snam_i128)INT64_C(3) + (snam_i128)INT64_C(134217728);  /* D = 402653184, faixa [-27670116110430109693, 27670116110698545149] */
    out[0] = snam_rt_q_to_f64((snam_i128)t11, (snam_u128)UINT64_C(402653184));
}

void snam_conj_ratio(const int64_t *restrict in, double *restrict out)
{
    snam_conj_ratio_one(in, out);
}

void snam_conj_ratio_n(const int64_t *restrict in, double *restrict out, size_t count)
{
    for (size_t i = 0; i < count; i++) snam_conj_ratio_one(in + i * 1, out + i * 1);
}
