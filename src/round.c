/*
 * SNAM — projeção do ponto na reta, com arredondamento correto.
 *
 * 1. Rápida: double-double com cota de erro (só em FE_TONEAREST).
 * 2. Intervalo inteiro: valor·2^P ∈ [L, U] com piso e teto exatos; a
 *    precisão sai da magnitude estimada e dobra se ainda houver dúvida.
 * 3. Cota de separação: para números algébricos existe P finito em que o
 *    intervalo não pode mais cruzar uma fronteira de arredondamento. Com ela
 *    o laço sempre termina: SNAM_EPREC só sobra para π, e, ln 2.
 * O resultado não depende do modo de arredondamento do chamador.
 */
#include "core.h"

#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>

_Static_assert(FLT_EVAL_METHOD == 0 || FLT_EVAL_METHOD == 16,
               "SNAM exige FLT_EVAL_METHOD 0 ou 16 (use SSE2)");

#ifndef SNAM_ROUND_MAX_PREC
#define SNAM_ROUND_MAX_PREC 65536
#endif

typedef struct { long mant, emin, emax; } fmt_t;
static const fmt_t F64 = {53, -1022, 1023};
static const fmt_t F32 = {24, -126, 127};

/* (M + δ)·2^-P, M ≥ 0, δ ∈ (0, 1) se sticky. O chamador garante que, com
 * sticky, há pelo menos dois bits abaixo do último bit mantido. */
static double round_scaled(const mpz_t M, long P, int sticky, const fmt_t *f, int neg) {
    if (!mpz_sgn(M)) return neg ? -0.0 : 0.0;
    const long bl = (long)mpz_sizeinbase(M, 2);
    const long E = bl - 1 - P;
    if (E > f->emax) return neg ? -INFINITY : INFINITY;
    long keep = f->mant;
    if (E < f->emin) keep = f->mant - (f->emin - E);
    if (keep < 0) return neg ? -0.0 : 0.0;           /* abaixo de meio subnormal */
    const long shift = bl - keep;
    uint64_t m;
    if (shift <= 0) {
        m = (uint64_t)mpz_get_ui(M) << -shift;
    } else {
        mpz_t t;
        mpz_init(t);
        mpz_fdiv_q_2exp(t, M, (mp_bitcnt_t)shift);
        m = (uint64_t)mpz_get_ui(t);
        mpz_clear(t);
        const int rb = mpz_tstbit(M, (mp_bitcnt_t)(shift - 1));
        const int st = sticky || (shift >= 2 && mpz_scan1(M, 0) < (mp_bitcnt_t)(shift - 1));
        if (rb && (st || (m & 1))) m++;
    }
    /* m ≤ 2^keep; valor = m·2^(shift − P) */
    const long ex = shift - P;
    if (m && (long)(64 - __builtin_clzll(m)) - 1 + ex > f->emax) return neg ? -INFINITY : INFINITY;
    double v = ldexp((double)m, (int)ex);
    return neg ? -v : v;
}

static double round_signed(const mpz_t z, long P, const fmt_t *f) {
    if (mpz_sgn(z) >= 0) return round_scaled(z, P, 0, f, 0);
    mpz_t a;
    mpz_init(a);
    mpz_neg(a, z);
    double r = round_scaled(a, P, 0, f, 1);
    mpz_clear(a);
    return r;
}

/* num/den com um único arredondamento */
static double round_ratio(const mpz_t num, const mpz_t den, const fmt_t *f) {
    const int neg = mpz_sgn(num) < 0;
    const long E = (long)mpz_sizeinbase(num, 2) - (long)mpz_sizeinbase(den, 2);
    if (E > f->emax + 2) return neg ? -INFINITY : INFINITY;
    if (E < f->emin - f->mant - 3) return neg ? -0.0 : 0.0;
    long P = f->mant + 4 - E;
    if (P < 0) P = 0;
    mpz_t a, q, r;
    mpz_inits(a, q, r, NULL);
    mpz_abs(a, num);
    mpz_mul_2exp(a, a, (mp_bitcnt_t)P);
    mpz_fdiv_qr(q, r, a, den);
    double v = round_scaled(q, P, mpz_sgn(r) != 0, f, neg);
    mpz_clears(a, q, r, NULL);
    return v;
}

/* ---------------- double-double ---------------- */

static inline void two_sum(double a, double b, double *s, double *e) {
    double x = a + b, z = x - a;
    *s = x;
    *e = (a - (x - z)) + (b - z);
}
static inline void fast_two_sum(double a, double b, double *s, double *e) {
    double x = a + b;
    *s = x;
    *e = b - (x - a);
}
static inline void two_prod(double a, double b, double *p, double *e) {
    double x = a * b;
    *p = x;
#if defined(__FMA__) || defined(__ARM_FEATURE_FMA)
    *e = __builtin_fma(a, b, -x);
#else
    const double C = 134217729.0;
    double ac = a * C, ah = ac - (ac - a), al = a - ah;
    double bc = b * C, bh = bc - (bc - b), bl = b - bh;
    *e = ((ah * bh - x) + ah * bl + al * bh) + al * bl;
#endif
}

/* Projeção em double-double com cota rigorosa. 1 = decidido. */
static int dd_try(double *od, float *of, const snam_num *x) {
    if (x->big || x->n > 64) return 0;
    double sh = 0, sl = 0, abs_sum = 0;
    for (uint32_t i = 0; i < x->n; i++) {
        double vh, vl;
        if (!snam__axis_dd(&vh, &vl, &x->k[i])) return 0;
        const int64_t c = x->c[i];
        const double ch = (double)c;
        const double cl = (double)((i128)c - (i128)ch);
        double p, pe, s, e;
        two_prod(ch, vh, &p, &pe);
        pe += ch * vl + cl * vh;
        two_sum(sh, p, &s, &e);
        sh = s;
        sl += e + pe;
        abs_sum += fabs(p);
    }
    double yh, yl;
    fast_two_sum(sh, sl, &yh, &yl);
    const int64_t D = x->den;
    if (D != 1) {
        const double Dd = (double)D, Dl = (double)((i128)D - (i128)Dd);
        const double q1 = yh / Dd;
        double ph, pl;
        two_prod(q1, Dd, &ph, &pl);
        const double r = (((yh - ph) - pl) + yl - q1 * Dl) / Dd;
        fast_two_sum(q1, r, &yh, &yl);
        abs_sum /= Dd;
    }
    const double err = abs_sum * (double)(x->n + 8) * 0x1p-99;
    if (!isfinite(err) || !isfinite(yh)) return 0;
    if (od) {
        const double r = yh + yl;
        const double ar = fabs(r);
        if (!(ar > 0x1p-1000 && ar < 0x1p1000)) return 0;
        const double dist = (yh - r) + yl;
        const double up = nextafter(r, INFINITY) - r, dn = r - nextafter(r, -INFINITY);
        if (!(dist + err < 0.5 * up && dist - err > -0.5 * dn)) return 0;
        *od = r;
    }
    if (of) {
        const float rf = (float)(yh + yl);
        const double ar = fabs((double)rf);
        if (!(ar > 0x1p-120 && ar < 0x1p120)) return 0;
        const double dist = (yh - (double)rf) + yl;
        const double up = (double)nextafterf(rf, INFINITY) - rf, dn = rf - (double)nextafterf(rf, -INFINITY);
        if (!(dist + err < 0.5 * up && dist - err > -0.5 * dn)) return 0;
        *of = rf;
    }
    return 1;
}

/* ---------------- intervalo inteiro ---------------- */

static long bitlen_z(const mpz_t z) { return mpz_sgn(z) ? (long)mpz_sizeinbase(z, 2) : 0; }

/* x·2^P ∈ [L, U], com largura de poucas unidades.
 * O erro de cada eixo é multiplicado pela coordenada: a guarda g inclui
 * log2(max|aᵢ| / D), senão coordenadas grandes (cancelamento) deixam o
 * intervalo com largura fixa e a precisão não adianta. */
static void enclose(mpz_t L, mpz_t U, const snam_num *x, long P) {
    mpz_t vl, vh, c, d;
    mpz_inits(vl, vh, c, d, NULL);
    long cb = 0;
    for (uint32_t i = 0; i < x->n; i++) {
        snam__get_coef(c, x, i);
        const long b = bitlen_z(c);
        if (b > cb) cb = b;
    }
    snam__get_den(d, x);
    long g = 3 + (cb > bitlen_z(d) ? cb - bitlen_z(d) + 1 : 0);
    for (uint32_t n = x->n; n; n >>= 1) g++;
    mpz_set_ui(L, 0);
    mpz_set_ui(U, 0);
    for (uint32_t i = 0; i < x->n; i++) {
        snam__axis_bounds(vl, vh, &x->k[i], P + g);
        snam__get_coef(c, x, i);
        if (mpz_sgn(c) > 0) { mpz_addmul(L, c, vl); mpz_addmul(U, c, vh); }
        else { mpz_addmul(L, c, vh); mpz_addmul(U, c, vl); }
    }
    mpz_mul_2exp(d, d, (mp_bitcnt_t)g);
    mpz_fdiv_q(L, L, d);
    mpz_cdiv_q(U, U, d);
    mpz_clears(vl, vh, c, d, NULL);
}

/* Grau do corpo (cota) e bits de M = Σ|aᵢ|·|conjugados do eixo i|. */
static void field_stats(const snam_num *x, double *deg, long *Mb, long *Db) {
    unsigned id[64], step[64];
    int ng = 0;
    double d = 1;
    long mb = 0;
    mpz_t c;
    mpz_init(c);
    for (uint32_t i = 0; i < x->n; i++) {
        for (int f = 0; f < FAC_MAX; f++) {
            uint32_t v = fac_get(x->k[i].a, f);
            if (!v) break;
            int q = 0;
            while (q < ng && id[q] != fac_id(v)) q++;
            if (q == ng && ng < 64) { id[ng] = fac_id(v); step[ng] = fac_type(v) ? 0 : ROOT_UNIT; ng++; }
            if (q < 64 && !fac_type(v)) step[q] = (unsigned)gcd_u64(step[q], fac_exp(v));
        }
        snam__get_coef(c, x, i);
        long b = bitlen_z(c) + snam__axis_conj_bits(&x->k[i]);
        if (b > mb) mb = b;
    }
    for (int q = 0; q < ng; q++) {
        if (id[q] >> 16) d *= snam__gens[id[q] & 0xFFFF]->deg;
        else d *= ROOT_UNIT / step[q];
    }
    long nb = 0;
    for (uint32_t n = x->n; n; n >>= 1) nb++;
    snam__get_den(c, x);
    *Db = bitlen_z(c);
    *Mb = mb + nb + 1;
    *deg = d;
    mpz_clear(c);
}

/* Precisão a partir da qual o intervalo não pode mais cruzar uma fronteira
 * de arredondamento (algébricos). s_bits: escala máxima da fronteira. */
static long separation_prec(const snam_num *x, long s_bits) {
    double d;
    long Mb, Db;
    field_stats(x, &d, &Mb, &Db);
    double p = (d - 1) * (double)(Mb + Db + s_bits + 8) + (double)(Mb + Db + s_bits) + 128;
    if (p > 1e15) return (long)1e15;
    return (long)p;
}

static int decide(double *od, float *of, const mpz_t L, const mpz_t U, long P) {
    double d = 0;
    float fl = 0;
    if (od) {
        double a = round_signed(L, P, &F64), b = round_signed(U, P, &F64);
        if (a != b || signbit(a) != signbit(b)) return 0;
        d = a;
    }
    if (of) {
        double a = round_signed(L, P, &F32), b = round_signed(U, P, &F32);
        if (a != b || signbit(a) != signbit(b)) return 0;
        fl = (float)a;
    }
    if (od) *od = d;
    if (of) *of = fl;
    return 1;
}

/*
 * Cancelamento grande (x pequeno perto do tamanho das coordenadas): em vez de
 * avaliar x com milhares de bits, usa x = N/(D·y), com y o produto dos outros
 * conjugados e N a norma, inteira e exata. Em Q(√p), x pequeno quer dizer
 * conjugado grande: y não cancela, e ~128 bits de y bastam. Se y também
 * cancelar, desiste (o laço normal continua com a garantia de sempre).
 * É a resposta do SNAM ao truque do FLINT (que guarda x^n como símbolo):
 * mesmo efeito, sem abrir mão da forma canônica.
 */
static int round_by_cofactor(double *od, float *of, const snam_num *x) {
    snam_num y;
    snam_num_init(&y);
    mpz_t N, D, Ly, Uy, M, L, U;
    mpz_inits(N, D, Ly, Uy, M, L, U, NULL);
    int ok = 0;
    if (snam__quad_cofactor(&y, N, x) == 0) {
        snam__get_den(D, x);
        long sy = 0;
        mpz_t c;
        mpz_init(c);
        for (uint32_t i = 0; i < y.n; i++) {
            snam__get_coef(c, &y, i);
            if (bitlen_z(c) > sy) sy = bitlen_z(c);
        }
        mpz_clear(c);
        for (long rel = 128; rel <= 1024 && !ok; rel *= 2) {
            const long Py = rel - sy;                  /* y·2^Py ∈ [Ly, Uy], ~rel bits */
            enclose(Ly, Uy, &y, Py);
            if (!mpz_sgn(Ly) || mpz_sgn(Ly) != mpz_sgn(Uy)) continue;
            const int neg = (mpz_sgn(N) < 0) != (mpz_sgn(Ly) < 0);
            if (mpz_sgn(Ly) < 0) { mpz_neg(Ly, Ly); mpz_neg(Uy, Uy); mpz_swap(Ly, Uy); }
            /* |x|·2^Q ∈ [|N|·2^(Q+Py) / (D·Uy), |N|·2^(Q+Py) / (D·Ly)] */
            const long ex = bitlen_z(N) - bitlen_z(D) - (bitlen_z(Uy) - Py);
            const long Q = rel + 8 - ex;
            const long sh = Q + Py;
            mpz_abs(M, N);
            mpz_mul(Ly, Ly, D);
            mpz_mul(Uy, Uy, D);
            if (sh >= 0) mpz_mul_2exp(M, M, (mp_bitcnt_t)sh);
            else { mpz_mul_2exp(Ly, Ly, (mp_bitcnt_t)-sh); mpz_mul_2exp(Uy, Uy, (mp_bitcnt_t)-sh); }
            mpz_fdiv_q(L, M, Uy);
            mpz_cdiv_q(U, M, Ly);
            if (neg) { mpz_neg(L, L); mpz_neg(U, U); mpz_swap(L, U); }
            ok = decide(od, of, L, U, Q);
        }
    }
    mpz_clears(N, D, Ly, Uy, M, L, U, NULL);
    snam_num_clear(&y);
    return ok;
}

/* log2 da escala das parcelas: max |aᵢ| / D */
static long term_scale(const snam_num *x) {
    mpz_t c;
    mpz_init(c);
    long cb = 0;
    for (uint32_t i = 0; i < x->n; i++) {
        snam__get_coef(c, x, i);
        if (bitlen_z(c) > cb) cb = bitlen_z(c);
    }
    snam__get_den(c, x);
    cb -= bitlen_z(c);
    mpz_clear(c);
    return cb;
}

/* Estimativa barata do cancelamento, em bits: as parcelas com os 53 bits
 * do topo de cada coordenada e o valor do eixo em double. -1 = não sabe. */
static long cancel_estimate(const snam_num *x) {
    enum { NMAX = 64 };
    if (x->n < 2 || x->n > NMAX) return -1;
    double d[NMAX];
    long e[NMAX], emax = LONG_MIN;
    for (uint32_t i = 0; i < x->n; i++) {
        double vh, vl;
        if (!snam__axis_dd(&vh, &vl, &x->k[i])) return -1;
        if (x->big) {
            d[i] = mpz_get_d_2exp(&e[i], x->z[i + 1]) * vh;
        } else {
            int ei;
            d[i] = frexp((double)x->c[i], &ei) * vh;
            e[i] = ei;
        }
        if (e[i] > emax) emax = e[i];
    }
    double sum = 0, mx = 0;
    for (uint32_t i = 0; i < x->n; i++) {
        const long de = e[i] - emax;
        const double t = de < -1000 ? 0.0 : ldexp(d[i], (int)de);
        sum += t;
        if (fabs(t) > mx) mx = fabs(t);
    }
    if (mx == 0) return -1;
    if (sum == 0) return 60;
    return (long)log2(mx / fabs(sum));
}

static snam_status round_num(double *od, float *of, const snam_num *x) {
    if (x->n == 0) { if (od) *od = 0.0; if (of) *of = 0.0f; return SNAM_OK; }
    if (snam_num_is_rational(x)) {
        if (!x->big && fegetround() == FE_TONEAREST) {
            const uint64_t an = u64_abs(x->c[0]), d = (uint64_t)x->den;
            if ((!od || (an <= (1ull << 53) && d <= (1ull << 53))) &&
                (!of || (an <= (1ull << 24) && d <= (1ull << 24)))) {
                if (od) *od = (double)x->c[0] / (double)x->den;
                if (of) *of = (float)x->c[0] / (float)x->den;
                return SNAM_OK;
            }
        }
        mpz_t n, d;
        mpz_inits(n, d, NULL);
        snam__get_coef(n, x, 0);
        snam__get_den(d, x);
        if (od) *od = round_ratio(n, d, &F64);
        if (of) *of = (float)round_ratio(n, d, &F32);
        mpz_clears(n, d, NULL);
        return SNAM_OK;
    }
    if (fegetround() == FE_TONEAREST && dd_try(od, of, x)) return SNAM_OK;

    const int alg = snam_num_is_algebraic(x);
    int tried = !alg || x->n < 2;
    if (!tried && x->big && term_scale(x) > 512 && cancel_estimate(x) >= 40) {
        /* cancelamento à vista com coordenadas grandes: nem tenta o caminho
           direto, que avaliaria os eixos com milhares de bits */
        tried = 1;
        if (round_by_cofactor(od, of, x)) return SNAM_OK;
    }
    const long cap = alg ? separation_prec(x, 1140) : SNAM_ROUND_MAX_PREC;
    mpz_t L, U, W;
    mpz_inits(L, U, W, NULL);
    snam_status s = SNAM_EPREC;
    long P = 96;
    for (;;) {
        enclose(L, U, x, P);
        if (decide(od, of, L, U, P)) { s = SNAM_OK; break; }
        if (!tried) {
            /* |x| ≤ max(|L|, |U|)·2^-P: cancelamento ≥ escala − isso */
            tried = 1;
            const long up = (bitlen_z(L) > bitlen_z(U) ? bitlen_z(L) : bitlen_z(U)) - P;
            if (term_scale(x) - up > 256 && round_by_cofactor(od, of, x)) { s = SNAM_OK; break; }
        }
        if (P >= cap) break;
        long next = 2 * P;
        if (mpz_sgn(L) == mpz_sgn(U) && mpz_sgn(L)) {
            /* magnitude conhecida: pula direto para a precisão necessária */
            const long E = (mpz_cmpabs(L, U) < 0 ? bitlen_z(L) : bitlen_z(U)) - 1 - P;
            mpz_sub(W, U, L);
            const long need = bitlen_z(W) + 72 - E;
            if (need > next) next = need;
        }
        P = next < cap ? next : cap;
    }
    mpz_clears(L, U, W, NULL);
    return s;
}

snam_status snam_num_to_double(double *out, const snam_num *x) { return round_num(out, NULL, x); }
snam_status snam_num_to_float(float *out, const snam_num *x) { return round_num(NULL, out, x); }

snam_status snam_num_sgn(int *sgn, const snam_num *x) {
    if (x->n == 0) { *sgn = 0; return SNAM_OK; }
    /* todos os eixos são positivos: coordenadas de mesmo sinal decidem */
    mpz_t c;
    mpz_init(c);
    int pos = 0, neg = 0;
    for (uint32_t i = 0; i < x->n; i++) {
        snam__get_coef(c, x, i);
        if (mpz_sgn(c) > 0) pos = 1; else neg = 1;
    }
    mpz_clear(c);
    if (!neg) { *sgn = 1; return SNAM_OK; }
    if (!pos) { *sgn = -1; return SNAM_OK; }
    const long cap = snam_num_is_algebraic(x) ? separation_prec(x, 0) : SNAM_ROUND_MAX_PREC;
    mpz_t L, U;
    mpz_inits(L, U, NULL);
    snam_status s = SNAM_EPREC;
    for (long P = 64;; P = 2 * P < cap ? 2 * P : cap) {
        enclose(L, U, x, P);
        if (mpz_sgn(L) > 0) { *sgn = 1; s = SNAM_OK; break; }
        if (mpz_sgn(U) < 0) { *sgn = -1; s = SNAM_OK; break; }
        if (P >= cap) break;
    }
    mpz_clears(L, U, NULL);
    return s;
}
