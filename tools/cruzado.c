/*
 * Comparação direta entre duas versões do SNAM.
 *
 * Usa só a API pública que as duas têm. Compile o mesmo arquivo contra cada
 * biblioteca e compare as saídas com diff. Cada linha traz: o status, o valor
 * exato em texto, o double e o float arredondados (em hexadecimal) e o
 * status do arredondamento, para FE_TONEAREST e FE_UPWARD.
 *
 *   cruzado [expressões] [semente]
 */
#include <fenv.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "snam/snam.h"

typedef enum { L_RAT, L_S2, L_S3, L_PI, L_E, L_IPI, O_ADD, O_SUB, O_MUL, O_DIV, O_NEG, O_POW } kind;
typedef struct { kind k; int a, b; long p, q; char big[48]; } node;

#define MAXN 64
static node T[MAXN];
static int nn;
static uint64_t rng, iter_seed;

static uint64_t rnd(void) {
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return rng;
}
static long rrange(long lo, long hi) { return lo + (long)(rnd() % (uint64_t)(hi - lo + 1)); }

static int gen(int depth) {
    int i = nn++;
    node *n = &T[i];
    memset(n, 0, sizeof *n);
    if (depth == 0 || nn > MAXN - 3 || rnd() % 4 == 0) {
        int r = (int)(rnd() % 10);
        if (r < 5) {
            n->k = L_RAT;
            if (rnd() % 6 == 0) {   /* numerador grande, até ~2^90 */
                snprintf(n->big, sizeof n->big, "%llu%llu/%ld",
                         (unsigned long long)(rnd() >> 1), (unsigned long long)(rnd() % 100000000000ull),
                         rrange(1, 1000000));
                if (rnd() & 1) n->big[0] = n->big[0] == '0' ? '1' : n->big[0];
            } else {
                n->p = rrange(-50, 50);
                n->q = rrange(1, 40);
                if (rnd() % 8 == 0) { n->p = (long)(rnd() >> 2) * (rnd() & 1 ? 1 : -1); n->q = (long)(rnd() >> 3) + 1; }
            }
        } else n->k = (kind)(L_S2 + (r - 5));
        return i;
    }
    int r = (int)(rnd() % 12);
    n->k = r < 3 ? O_ADD : r < 5 ? O_SUB : r < 8 ? O_MUL : r < 9 ? O_DIV : r < 10 ? O_NEG : O_POW;
    n->a = gen(depth - 1);
    if (n->k == O_POW) n->p = rrange(-2, 4);
    else if (n->k != O_NEG) n->b = gen(depth - 1);
    T[i] = *n;
    return i;
}

/* ----- avaliação exata ----- */
static snam_status ev(snam_num *out, int i) {
    node *n = &T[i];
    snam_num a, b;
    snam_status s = SNAM_OK;
    switch (n->k) {
    case L_RAT: return n->big[0] ? snam_num_set_str(out, n->big) : snam_num_set_q(out, n->p, (unsigned long)n->q);
    case L_S2: return snam_num_set_sqrt2(out);
    case L_S3: return snam_num_set_sqrt3(out);
    case L_PI: return snam_num_set_pi(out);
    case L_E: return snam_num_set_e(out);
    case L_IPI: s = snam_num_set_pi(out); return s ? s : snam_num_pow_si(out, out, -1);
    default: break;
    }
    snam_num_init(&a); snam_num_init(&b);
    s = ev(&a, n->a);
    if (!s && n->k != O_NEG && n->k != O_POW) s = ev(&b, n->b);
    if (!s) switch (n->k) {
        case O_ADD: s = snam_num_add(out, &a, &b); break;
        case O_SUB: s = snam_num_sub(out, &a, &b); break;
        case O_MUL: s = snam_num_mul(out, &a, &b); break;
        case O_DIV: s = snam_num_div(out, &a, &b); break;
        case O_NEG: s = snam_num_neg(out, &a); break;
        case O_POW: s = snam_num_pow_si(out, &a, n->p); break;
        default: s = SNAM_EINVAL;
    }
    snam_num_clear(&a); snam_num_clear(&b);
    return s;
}


int main(int argc, char **argv) {
    long iters = argc > 1 ? atol(argv[1]) : 20000;
    rng = argc > 2 ? strtoull(argv[2], NULL, 10) : 1;
    if (!rng) rng = 1;
    snam_set_limits((snam_limits){2048, 1u << 16});
    snam_num v;
    snam_num_init(&v);
    for (long it = 0; it < iters; it++) {
        iter_seed = rng;
        nn = 0;
        int root = gen((int)rrange(1, 5));
        snam_status s = ev(&v, root);
        if (s) { printf("%ld %s\n", it, snam_status_str(s)); continue; }
        char *t = snam_num_to_str(&v, SNAM_FMT_ASCII);
        printf("%ld ok %s", it, t);
        free(t);
        const int modes[2] = {FE_TONEAREST, FE_UPWARD};
        for (int m = 0; m < 2; m++) {
            fesetround(modes[m]);
            double d = 0;
            float f = 0;
            snam_status sd = snam_num_to_double(&d, &v);
            snam_status sf = snam_num_to_float(&f, &v);
            fesetround(FE_TONEAREST);
            printf(" | %s %a %s %a", snam_status_str(sd), d, snam_status_str(sf), (double)f);
        }
        printf("\n");
    }
    snam_num_clear(&v);
    return 0;
}
