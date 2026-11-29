#include <string.h>
#include "snam/snam.h"
#include "check.h"

static int count_op(const snam_ir *ir, snam_op op) {
    int c = 0;
    for (uint32_t i = 0; i < ir->n; i++) c += ir->nodes[i].op == op;
    return c;
}

int main(void) {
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
        /* √2 sobrando: não é racional */
        snam_ir_init(&ir);
        a = snam_ir_input(&ir, 0);
        snam_ir_input_range(&ir, 0, -10, 10);
        snam_ir_output(&ir, snam_ir_mul(&ir, a, snam_ir_const(&ir, &s2)));
        f = tmpfile();
        CHECK(snam_ir_emit_c_ratio(&ir, f, "g") == SNAM_ENOTREPR);
        fclose(f);
        snam_ir_clear(&ir);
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
        snam_ir_clear(&ir);
    }

    snam_num_clear(&s2); snam_num_clear(&two); snam_num_clear(&three); snam_num_clear(&v);
    snam_num_clear(&in); snam_num_clear(&out);
    CHECK_DONE();
}
