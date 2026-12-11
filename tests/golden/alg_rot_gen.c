/* Gerado pelo SNAM (modo algébrico). Não edite.
 * Cada nó é um ponto de coordenadas inteiras t_m na base {1, √2, √3, √6}
 * sobre um denominador fixo D: valor = Σ t_m·√cp_m / D. Só a saída
 * arredonda, uma vez, na projeção para f64. */
#include <stddef.h>
#include <stdint.h>
#include "snam/rt_alg.h"

static const snam_rt_alg snam_alg_rot_b0 = {
    .k = 2, .n = 4, .p = {2, 3}, .cp = {1, 2, 3, 6},
    .bh = {0x1p-3, 0x1.6a09e667f3bcdp-3, 0x1.bb67ae8584caap-3, 0x1.3988e1409212ep-2},
    .bl = {0x0p+0, -0x1.bdd3413b26456p-57, 0x1.cec95d0b5c1e3p-57, 0x1.f40c86450c869p-56},
    .bs = {0x1p-3, 0x1.6a09e64p-3, 0x1.bb67ae8p-3, 0x1.3988e14p-2},
    .bm = {0x0p+0, 0x1.3f9de68p-30, 0x1.6132a8p-33, 0x1.2425cp-35},
    .D = (snam_u128)UINT64_C(8),
};

static inline void snam_alg_rot_one(const int64_t *restrict in, double *restrict out)
{
    const int64_t t0_0 = in[0];  /* eixo √1, D = 1, faixa [-1048576, 1048576] */
    const int64_t t1_0 = in[1];  /* eixo √1, D = 1, faixa [-1048576, 1048576] */
    const int64_t t3_0 = t1_0;  /* eixo √1, D = 2, faixa [-1048576, 1048576] */
    const int64_t t4_0 = t0_0 * INT64_C(2) + t3_0;  /* eixo √1, D = 2, faixa [-3145728, 3145728] */
    const int64_t t6_2 = t1_0;  /* eixo √3, D = 2, faixa [-1048576, 1048576] */
    const int64_t t11_1 = t4_0;  /* eixo √2, D = 8, faixa [-3145728, 3145728] */
    const int64_t t11_3 = t4_0;  /* eixo √6, D = 8, faixa [-3145728, 3145728] */
    const int64_t t12_1 = t6_2 * INT64_C(3);  /* eixo √2, D = 8, faixa [-3145728, 3145728] */
    const int64_t t12_3 = -t6_2;  /* eixo √6, D = 8, faixa [-1048576, 1048576] */
    const int64_t t13_1 = t11_1 + -t12_1;  /* eixo √2, D = 8, faixa [-6291456, 6291456] */
    const int64_t t13_3 = t11_3 + -t12_3;  /* eixo √6, D = 8, faixa [-4194304, 4194304] */
    const int64_t t14_1 = -t4_0;  /* eixo √2, D = 8, faixa [-3145728, 3145728] */
    const int64_t t14_3 = t4_0;  /* eixo √6, D = 8, faixa [-3145728, 3145728] */
    const int64_t t15_1 = t6_2 * INT64_C(3);  /* eixo √2, D = 8, faixa [-3145728, 3145728] */
    const int64_t t15_3 = t6_2;  /* eixo √6, D = 8, faixa [-1048576, 1048576] */
    const int64_t t16_1 = t14_1 + t15_1;  /* eixo √2, D = 8, faixa [-6291456, 6291456] */
    const int64_t t16_3 = t14_3 + t15_3;  /* eixo √6, D = 8, faixa [-4194304, 4194304] */
    {
        double sh, sl, ab, r;
        snam_rt_alg_first26(&sh, &sl, &ab, (double)t13_1, snam_alg_rot_b0.bs[1], snam_alg_rot_b0.bm[1], snam_alg_rot_b0.bl[1]);
        snam_rt_alg_acc26(&sh, &sl, &ab, (double)t13_3, snam_alg_rot_b0.bs[3], snam_alg_rot_b0.bm[3], snam_alg_rot_b0.bl[3]);
        if (__builtin_expect(snam_rt_alg_done(&r, sh, sl, ab, 0x1.20000030012p-74), 1)) {
            out[0] = r;
        } else {
            const snam_i128 c[4] = {0, (snam_i128)t13_1, 0, (snam_i128)t13_3};
            out[0] = snam_rt_alg_exact(c, &snam_alg_rot_b0, r);
        }
    }
    {
        double sh, sl, ab, r;
        snam_rt_alg_first26(&sh, &sl, &ab, (double)t16_1, snam_alg_rot_b0.bs[1], snam_alg_rot_b0.bm[1], snam_alg_rot_b0.bl[1]);
        snam_rt_alg_acc26(&sh, &sl, &ab, (double)t16_3, snam_alg_rot_b0.bs[3], snam_alg_rot_b0.bm[3], snam_alg_rot_b0.bl[3]);
        if (__builtin_expect(snam_rt_alg_done(&r, sh, sl, ab, 0x1.20000030012p-74), 1)) {
            out[1] = r;
        } else {
            const snam_i128 c[4] = {0, (snam_i128)t16_1, 0, (snam_i128)t16_3};
            out[1] = snam_rt_alg_exact(c, &snam_alg_rot_b0, r);
        }
    }
}

void snam_alg_rot(const int64_t *restrict in, double *restrict out)
{
    snam_alg_rot_one(in, out);
}

void snam_alg_rot_n(const int64_t *restrict in, double *restrict out, size_t count)
{
    for (size_t i = 0; i < count; i++) snam_alg_rot_one(in + i * 2, out + i * 2);
}
