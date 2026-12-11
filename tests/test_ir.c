#include <string.h>
#include "snam/snam.h"
#include "check.h"

static int count_op(const snam_ir *ir, snam_op op) {
    int c = 0;
    for (uint32_t i = 0; i < ir->n; i++) c += ir->nodes[i].op == op;
    return c;
}

static void test_reachable_evaluation(void) {
    snam_num terms[2], result[2];
    for (int i = 0; i < 2; i++) {
        snam_num_init(&terms[i]);
        snam_num_init(&result[i]);
    }
    CHECK_OK(snam_num_set_pi(&terms[0]));
    CHECK_OK(snam_num_set_e(&terms[1]));
    CHECK_OK(snam_num_add(&terms[0], &terms[0], &terms[1]));

    snam_ir ir;
    snam_ir_init(&ir);
    snam_ref input = snam_ir_input(&ir, 0);
    snam_ref square = snam_ir_mul(&ir, input, input);
    snam_ir_output(&ir, input);

    snam_limits saved = snam_get_limits();
    snam_set_limits((snam_limits){2, saved.max_coef_bits});
    CHECK_OK(snam_ir_eval(&ir, terms, result));
    CHECK(snam_num_equal(&result[0], &terms[0]));
    snam_ir_output(&ir, square);
    CHECK(snam_ir_eval(&ir, terms, result) == SNAM_ELIMIT);
    snam_set_limits(saved);

    snam_ir_clear(&ir);
    for (int i = 0; i < 2; i++) {
        snam_num_clear(&terms[i]);
        snam_num_clear(&result[i]);
    }
}

static void test_constant_codegen(void) {
    snam_num constant;
    snam_num_init(&constant);
    mpq_t q;
    mpq_init(q);
    mpq_set_ui(q, 1, 1);
    mpz_mul_2exp(mpq_numref(q), mpq_numref(q), 80);
    CHECK_OK(snam_num_set_mpq(&constant, q));

    snam_ir ir;
    snam_ir_init(&ir);
    snam_ir_output(&ir, snam_ir_const(&ir, &constant));
    FILE *f = tmpfile();
    CHECK(f != NULL);
    if (f) {
        CHECK_OK(snam_ir_emit_c_ratio(&ir, f, "g"));
        rewind(f);
        char buf[1024];
        size_t len = fread(buf, 1, sizeof buf - 1, f);
        buf[len] = 0;
        CHECK(strstr(buf, "const snam_i128 t0 = SNAM_I128(") != NULL);
        CHECK(strstr(buf, "(void)in;") != NULL);
        CHECK(strstr(buf, "g_one(in, out + i * 1);") != NULL);
        fclose(f);
    }
    snam_ir_clear(&ir);

    mpz_mul_2exp(mpq_numref(q), mpq_numref(q), 1000);
    CHECK_OK(snam_num_set_mpq(&constant, q));
    snam_ir_init(&ir);
    snam_ir_output(&ir, snam_ir_const(&ir, &constant));
    f = tmpfile();
    CHECK(f != NULL);
    if (f) {
        CHECK(snam_ir_emit_c(&ir, f, "g", SNAM_FP_STRICT) == SNAM_ERANGE);
        CHECK(ftell(f) == 0);
        fclose(f);
    }
    snam_ir_clear(&ir);
    snam_num_clear(&constant);
    mpq_clear(q);
}

int main(void) {
    test_reachable_evaluation();
    test_constant_codegen();
    snam_num s2, two, three, v;
    snam_num_init(&s2); snam_num_init(&two); snam_num_init(&three); snam_num_init(&v);
    snam_num_set_sqrt2(&s2); snam_num_set_si(&two, 2); snam_num_set_si(&three, 3);

    /* y = x · (3 + 2√2)(3 − 2√2) + 1/3  →  y = x + 1/3 */
    snam_ir ir;
    snam_ir_init(&ir);
    snam_ref x = snam_ir_input(&ir, 0);
    snam_ref k3 = snam_ir_const(&ir, &three);
    snam_ref t = snam_ir_mul(&ir, snam_ir_const(&ir, &two), snam_ir_const(&ir, &s2));
    snam_ref p = snam_ir_add(&ir, k3, t);
    snam_ref q = snam_ir_sub(&ir, k3, t);
    snam_ref y = snam_ir_add(&ir, snam_ir_mul(&ir, x, snam_ir_mul(&ir, p, q)), snam_ir_const_q(&ir, 1, 3));
    snam_ir_output(&ir, y);
    CHECK(ir.err == SNAM_OK);
    CHECK(count_op(&ir, SNAM_OP_MUL) == 0);          /* produto dos conjugados sumiu */
    CHECK(ir.nodes[y].op == SNAM_OP_ADD);

    snam_num in, out;
    snam_num_init(&in); snam_num_init(&out);
    snam_num_set_si(&in, 5);
    CHECK_OK(snam_ir_eval(&ir, &in, &out));
    CHECK_STR(&out, SNAM_FMT_ASCII, "16/3");

    /* reuso de nós e comutatividade */
    snam_ref w = snam_ir_input(&ir, 1);
    CHECK(snam_ir_add(&ir, x, w) == snam_ir_add(&ir, w, x));
    CHECK(snam_ir_mul(&ir, x, w) == snam_ir_mul(&ir, w, x));
    CHECK(snam_ir_sub(&ir, x, x) == snam_ir_const_q(&ir, 0, 1));
    CHECK(snam_ir_neg(&ir, snam_ir_neg(&ir, x)) == x);

    /* emissão estrita: sem FMA, constante em hexadecimal */
    {
        char buf[4096] = {0};
        FILE *f = tmpfile();
        CHECK(f != NULL);
        CHECK_OK(snam_ir_emit_c(&ir, f, "snam_fn", SNAM_FP_STRICT));
        rewind(f);
        size_t len = fread(buf, 1, sizeof buf - 1, f);
        buf[len] = 0;
        fclose(f);
        CHECK(strstr(buf, "0x1.5555555555555p-2") != NULL);   /* fl(1/3) */
        CHECK(strstr(buf, "= fma(") == NULL);
        CHECK(strstr(buf, "sqrt2") == NULL);                  /* nada simbólico sobra */
    }
    snam_ir_clear(&ir);

    /* contração FMA: z = a·b + c */
    snam_ir_init(&ir);
    snam_ref a = snam_ir_input(&ir, 0), b = snam_ir_input(&ir, 1), c = snam_ir_input(&ir, 2);
    snam_ir_output(&ir, snam_ir_add(&ir, snam_ir_mul(&ir, a, b), c));
    snam_ir_contract_fma(&ir);
    CHECK(count_op(&ir, SNAM_OP_FMA) == 1);
    {
        snam_num ins[3], o;
        for (int i = 0; i < 3; i++) { snam_num_init(&ins[i]); snam_num_set_si(&ins[i], i + 2); }
        snam_num_init(&o);
        CHECK_OK(snam_ir_eval(&ir, ins, &o));
        CHECK_STR(&o, SNAM_FMT_ASCII, "10");
        for (int i = 0; i < 3; i++) snam_num_clear(&ins[i]);
        snam_num_clear(&o);
        FILE *f = tmpfile();
        CHECK(snam_ir_emit_c(&ir, f, "g", SNAM_FP_STRICT) == SNAM_EINVAL);  /* estrito recusa FMA */
        fclose(f);
    }
    snam_ir_clear(&ir);

    /* produto com dois usos não vira FMA */
    snam_ir_init(&ir);
    a = snam_ir_input(&ir, 0); b = snam_ir_input(&ir, 1);
    snam_ref m = snam_ir_mul(&ir, a, b);
    snam_ir_output(&ir, snam_ir_add(&ir, m, a));
    snam_ir_output(&ir, m);
    snam_ir_contract_fma(&ir);
    CHECK(count_op(&ir, SNAM_OP_FMA) == 0);
    snam_ir_clear(&ir);

    /* modo racional: recusas e escolha de tipo */
    {
        char buf[8192];
        FILE *f;
        size_t len;
        /* √2 sobrando: antes era recusado; agora o ponto ganha o eixo √2
           (modo algébrico) e a saída projeta com snam/rt_alg.h */
        snam_ir_init(&ir);
        a = snam_ir_input(&ir, 0);
        snam_ir_input_range(&ir, 0, -10, 10);
        snam_ir_output(&ir, snam_ir_mul(&ir, a, snam_ir_const(&ir, &s2)));
        f = tmpfile();
        CHECK(snam_ir_emit_c_ratio(&ir, f, "g") == SNAM_OK);
        rewind(f);
        len = fread(buf, 1, sizeof buf - 1, f);
        buf[len] = 0;
        CHECK(strstr(buf, "snam_rt_alg_done(") != NULL);
        CHECK(strstr(buf, "snam_rt_alg_exact(c, &g_b0, r)") != NULL);
        CHECK(strstr(buf, "modo algébrico") != NULL);
        fclose(f);
        snam_ir_clear(&ir);
        /* π não é algébrico: continua recusado */
        {
            snam_num pi;
            snam_num_init(&pi);
            snam_num_set_pi(&pi);
            snam_ir_init(&ir);
            a = snam_ir_input(&ir, 0);
            snam_ir_input_range(&ir, 0, -10, 10);
            snam_ir_output(&ir, snam_ir_mul(&ir, a, snam_ir_const(&ir, &pi)));
            f = tmpfile();
            CHECK(snam_ir_emit_c_ratio(&ir, f, "g") == SNAM_ENOTREPR);
            fclose(f);
            snam_ir_clear(&ir);
            snam_num_clear(&pi);
        }
        /* entrada sem faixa */
        snam_ir_init(&ir);
        snam_ir_output(&ir, snam_ir_add(&ir, snam_ir_input(&ir, 0), snam_ir_const_q(&ir, 1, 3)));
        f = tmpfile();
        CHECK(snam_ir_emit_c_ratio(&ir, f, "g") == SNAM_EINVAL);
        fclose(f);
        snam_ir_clear(&ir);
        /* n³ com n de 64 bits estoura 128 bits: recusa em vez de gerar */
        snam_ir_init(&ir);
        a = snam_ir_input(&ir, 0);
        snam_ir_input_range(&ir, 0, -INT64_MAX, INT64_MAX);
        snam_ir_output(&ir, snam_ir_mul(&ir, snam_ir_mul(&ir, a, a), a));
        f = tmpfile();
        CHECK(snam_ir_emit_c_ratio(&ir, f, "g") == SNAM_ERANGE);
        fclose(f);
        snam_ir_clear(&ir);
        /* faixa pequena: tudo em int64, sem __int128 nos nós */
        snam_ir_init(&ir);
        a = snam_ir_input(&ir, 0);
        snam_ir_input_range(&ir, 0, -1000, 1000);
        snam_ir_output(&ir, snam_ir_add(&ir, snam_ir_mul(&ir, a, a), snam_ir_const_q(&ir, 2, 7)));
        f = tmpfile();
        CHECK_OK(snam_ir_emit_c_ratio(&ir, f, "g"));
        rewind(f);
        len = fread(buf, 1, sizeof buf - 1, f);
        buf[len] = 0;
        fclose(f);
        CHECK(strstr(buf, "const snam_i128") == NULL);
        CHECK(strstr(buf, "UINT64_C(7)") != NULL);
        CHECK(strstr(buf, "snam_rt_affine_f64x4") == NULL);
        snam_ir_clear(&ir);
        /* -INT64_MIN precisa de um numerador maior que int64_t. */
        snam_ir_init(&ir);
        a = snam_ir_input(&ir, 0);
        snam_ir_input_range(&ir, 0, INT64_MIN, INT64_MAX);
        snam_ir_output(&ir, snam_ir_neg(&ir, a));
        f = tmpfile();
        CHECK(f != NULL);
        if (f) {
            CHECK_OK(snam_ir_emit_c_ratio(&ir, f, "g"));
            rewind(f);
            len = fread(buf, 1, sizeof buf - 1, f);
            buf[len] = 0;
            CHECK(strstr(buf, "const snam_i128 t1 = (snam_i128)t0 *") != NULL);
            fclose(f);
        }
        snam_ir_clear(&ir);
    }

    snam_num_clear(&s2); snam_num_clear(&two); snam_num_clear(&three); snam_num_clear(&v);
    snam_num_clear(&in); snam_num_clear(&out);

    snam_ir_init(&ir);
    CHECK(snam_ir_neg(&ir, SNAM_REF_NONE) == SNAM_REF_NONE);
    CHECK(ir.err == SNAM_EINVAL);
    snam_ir_clear(&ir);
    snam_ir_init(&ir);
    snam_ir_input_range(&ir, UINT32_MAX, 0, 1);
    CHECK(ir.err == SNAM_ERANGE);
    snam_ir_clear(&ir);
    CHECK_DONE();
}
