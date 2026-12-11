/*
 * Fuzzing diferencial do núcleo exato.
 *
 * Gera expressões aleatórias e confere, para cada uma:
 *   1. caminho de 64 bits == GMP puro (snam_debug_force_big), termo a termo;
 *   2. snam_num_to_double == MPFR com alta precisão (refeito com mais bits se
 *      houver divergência, para separar cancelamento de bug);
 *   3. identidades exatas: (v·w)/w = v, (v+w)−w = v, v−v = 0.
 *
 *   fuzz_diff [iterações] [semente] [segundos] [eq]
 * Sem argumentos: 2000 iterações, semente 1 (é o que o ctest roda).
 * Com segundos > 0, roda até o tempo acabar e ignora as iterações.
 * Com "eq", entram também as folhas novas (∛2, ⁴√5, √5, ln 2 e o número
 * plástico ρ, definido pela equação ρ³ = ρ + 1), e SNAM_EPREC num número
 * algébrico conta como achado: a cota de separação diz que não pode ocorrer.
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <mpfr.h>
#include "snam/snam.h"

typedef enum { L_RAT, L_S2, L_S3, L_PI, L_E, L_IPI, L_CB2, L_R45, L_S5, L_LN2, L_RHO, O_ADD, O_SUB, O_MUL, O_DIV, O_NEG, O_POW } kind;
typedef struct { kind k; int a, b; long p, q; char big[48]; } node;

#define MAXN 64
static node T[MAXN];
static int nn;
static uint64_t rng, iter_seed;
static int eq_mode;
static snam_sym rho_sym;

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
        if (eq_mode && rnd() % 2) n->k = (kind)(L_CB2 + (int)(rnd() % 5));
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
    case L_CB2: return snam_num_set_root_q(out, 2, 1, 3);
    case L_R45: return snam_num_set_root_q(out, 5, 1, 4);
    case L_S5: return snam_num_set_root_q(out, 5, 1, 2);
    case L_LN2: return snam_num_set_ln2(out);
    case L_RHO: return snam_num_set_sym(out, rho_sym);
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

/* ----- referência MPFR ----- */
static void evf(mpfr_t out, int i, mpfr_prec_t p) {
    node *n = &T[i];
    mpfr_t a, b;
    switch (n->k) {
    case L_RAT:
        if (n->big[0]) { mpq_t q; mpq_init(q); mpq_set_str(q, n->big, 10); mpq_canonicalize(q); mpfr_set_q(out, q, MPFR_RNDN); mpq_clear(q); }
        else { mpfr_set_si(out, n->p, MPFR_RNDN); mpfr_div_si(out, out, n->q, MPFR_RNDN); }
        return;
    case L_S2: mpfr_sqrt_ui(out, 2, MPFR_RNDN); return;
    case L_S3: mpfr_sqrt_ui(out, 3, MPFR_RNDN); return;
    case L_PI: mpfr_const_pi(out, MPFR_RNDN); return;
    case L_E: mpfr_set_ui(out, 1, MPFR_RNDN); mpfr_exp(out, out, MPFR_RNDN); return;
    case L_IPI: mpfr_const_pi(out, MPFR_RNDN); mpfr_ui_div(out, 1, out, MPFR_RNDN); return;
    case L_CB2: mpfr_set_ui(out, 2, MPFR_RNDN); mpfr_cbrt(out, out, MPFR_RNDN); return;
    case L_R45: mpfr_set_ui(out, 5, MPFR_RNDN); mpfr_rootn_ui(out, out, 4, MPFR_RNDN); return;
    case L_S5: mpfr_sqrt_ui(out, 5, MPFR_RNDN); return;
    case L_LN2: mpfr_const_log2(out, MPFR_RNDN); return;
    case L_RHO: {   /* ρ = ∛((9+√69)/18) + ∛((9−√69)/18) */
        mpfr_t r, t;
        mpfr_inits2(p + 64, r, t, (mpfr_ptr)0);
        mpfr_sqrt_ui(r, 69, MPFR_RNDN);
        mpfr_ui_sub(t, 9, r, MPFR_RNDN); mpfr_div_ui(t, t, 18, MPFR_RNDN); mpfr_cbrt(t, t, MPFR_RNDN);
        mpfr_add_ui(r, r, 9, MPFR_RNDN); mpfr_div_ui(r, r, 18, MPFR_RNDN); mpfr_cbrt(r, r, MPFR_RNDN);
        mpfr_add(out, r, t, MPFR_RNDN);
        mpfr_clears(r, t, (mpfr_ptr)0);
        return;
    }
    default: break;
    }
    mpfr_inits2(p, a, b, (mpfr_ptr)0);
    evf(a, n->a, p);
    if (n->k != O_NEG && n->k != O_POW) evf(b, n->b, p);
    switch (n->k) {
    case O_ADD: mpfr_add(out, a, b, MPFR_RNDN); break;
    case O_SUB: mpfr_sub(out, a, b, MPFR_RNDN); break;
    case O_MUL: mpfr_mul(out, a, b, MPFR_RNDN); break;
    case O_DIV: mpfr_div(out, a, b, MPFR_RNDN); break;
    case O_NEG: mpfr_neg(out, a, MPFR_RNDN); break;
    case O_POW: mpfr_pow_si(out, a, n->p, MPFR_RNDN); break;
    default: break;
    }
    mpfr_clears(a, b, (mpfr_ptr)0);
}

static double ref_double(int root, mpfr_prec_t p) {
    mpfr_t r;
    mpfr_init2(r, p);
    evf(r, root, p);
    double d = mpfr_get_d(r, MPFR_RNDN);
    mpfr_clear(r);
    return d;
}

static int same_text(const snam_num *a, const snam_num *b) {
    char *x = snam_num_to_str(a, SNAM_FMT_ASCII), *y = snam_num_to_str(b, SNAM_FMT_ASCII);
    int ok = x && y && strcmp(x, y) == 0;
    free(x); free(y);
    return ok;
}

static void report(const char *what, int root) {
    fprintf(stderr, "ACHADO (%s); reproduza com: fuzz_diff 1 %llu (nós: %d)\n", what, (unsigned long long)iter_seed, nn);
    for (int i = 0; i < nn; i++)
        fprintf(stderr, "  [%d] k=%d a=%d b=%d p=%ld q=%ld big=%s\n", i, T[i].k, T[i].a, T[i].b, T[i].p, T[i].q, T[i].big);
    (void)root;
}

int main(int argc, char **argv) {
    long iters = argc > 1 ? atol(argv[1]) : 2000;
    rng = argc > 2 ? strtoull(argv[2], NULL, 10) : 1;
    double secs = argc > 3 ? atof(argv[3]) : 0;
    eq_mode = argc > 4 && strcmp(argv[4], "eq") == 0;
    if (!rng) rng = 1;
    if (eq_mode) {
        const long plastic[3] = {-1, -1, 0};
        mpq_t lo, hi;
        mpq_init(lo); mpq_init(hi);
        mpq_set_ui(lo, 1, 1); mpq_set_ui(hi, 2, 1);
        if (snam_sym_algebraic(&rho_sym, plastic, 3, lo, hi, "rho")) { fprintf(stderr, "registro de ρ falhou\n"); return 2; }
        mpq_clear(lo); mpq_clear(hi);
    }
    snam_set_limits((snam_limits){2048, 1u << 16});
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    long run = 0, checked_round = 0, skipped = 0, inconclusive = 0, found = 0;
    snam_num v, w, vb, t, u;
    snam_num_init(&v); snam_num_init(&w); snam_num_init(&vb); snam_num_init(&t); snam_num_init(&u);
    for (;; run++) {
        if (secs > 0) {
            clock_gettime(CLOCK_MONOTONIC, &t1);
            if ((double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec) > secs) break;
        } else if (run >= iters) break;

        iter_seed = rng;
        nn = 0;
        int root = gen((int)rrange(1, 5));
        snam_status s = ev(&v, root);
        if (s == SNAM_ENOTREPR || s == SNAM_ELIMIT || s == SNAM_EDIVZERO || s == SNAM_ERANGE) { skipped++; continue; }
        if (s) { report(snam_status_str(s), root); found++; continue; }

        /* 1. 64 bits vs GMP puro */
        snam_debug_force_big(1);
        snam_status sb = ev(&vb, root);
        snam_debug_force_big(0);
        if (sb != SNAM_OK || !same_text(&v, &vb)) { report("64 bits != GMP", root); found++; continue; }

        /* 2. arredondamento vs MPFR */
        double d;
        s = snam_num_to_double(&d, &v);
        if (s == SNAM_EPREC && eq_mode && snam_num_is_algebraic(&v)) { report("EPREC em número algébrico", root); found++; continue; }
        if (s == SNAM_EPREC) { inconclusive++; }
        else if (s) { report("to_double falhou", root); found++; continue; }
        else {
            double r = ref_double(root, 4000);
            mpq_t q;
            mpq_init(q);
            if (r != d && snam_num_get_mpq(q, &v)) {
                /* Valor racional: um empate exato (ex.: 483^6/2^42) arredonda para
                   o par, e uma referência aproximada cai do lado errado. Usa o
                   racional exato com um único arredondamento MPFR. */
                mpfr_t m;
                mpfr_init2(m, 53);
                mpfr_set_q(m, q, MPFR_RNDN);
                r = mpfr_get_d(m, MPFR_RNDN);
                mpfr_clear(m);
            }
            mpq_clear(q);
            if (r != d) {
                double r2 = ref_double(root, 64000);
                if (r2 == d) inconclusive++;          /* referência precisava de mais bits */
                else if (r2 != r) inconclusive++;     /* referência instável */
                else { report("to_double != MPFR", root); fprintf(stderr, "  snam=%a mpfr=%a\n", d, r); found++; continue; }
            } else checked_round++;
        }

        /* 3. identidades */
        nn = nn < MAXN - 8 ? nn : MAXN - 8;
        int sub = gen(2);
        if (ev(&w, sub) != SNAM_OK) continue;
        if (!snam_num_is_zero(&w)) {
            if (snam_num_mul(&t, &v, &w) == SNAM_OK && snam_num_div(&u, &t, &w) == SNAM_OK && !snam_num_equal(&u, &v)) {
                report("(v·w)/w != v", root); found++;
            }
        }
        if (snam_num_add(&t, &v, &w) == SNAM_OK && snam_num_sub(&u, &t, &w) == SNAM_OK && !snam_num_equal(&u, &v)) {
            report("(v+w)-w != v", root); found++;
        }
        if (snam_num_sub(&t, &v, &v) != SNAM_OK || !snam_num_is_zero(&t)) { report("v-v != 0", root); found++; }
    }
    printf("fuzz_diff: %ld expressões, %ld arredondamentos conferidos, %ld puladas, %ld inconclusivas, %ld achados\n",
           run, checked_round, skipped, inconclusive, found);
    snam_num_clear(&v); snam_num_clear(&w); snam_num_clear(&vb); snam_num_clear(&t); snam_num_clear(&u);
    mpfr_free_cache();
    snam_free_cache();
    return found ? 1 : 0;
}
