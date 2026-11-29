/* Mini-harness de testes: sem dependências. */
#ifndef SNAM_CHECK_H
#define SNAM_CHECK_H
#include <stdio.h>
#include <stdlib.h>

static int check_failures = 0;
#define CHECK(cond) do { if (!(cond)) { \
    fprintf(stderr, "%s:%d: falhou: %s\n", __FILE__, __LINE__, #cond); check_failures++; } } while (0)
#define CHECK_OK(expr) do { snam_status _s = (expr); if (_s != SNAM_OK) { \
    fprintf(stderr, "%s:%d: %s → %s\n", __FILE__, __LINE__, #expr, snam_status_str(_s)); check_failures++; } } while (0)
#define CHECK_STR(x, fmt, expect) do { char *_t = snam_num_to_str((x), (fmt)); \
    if (!_t || strcmp(_t, (expect)) != 0) { fprintf(stderr, "%s:%d: esperado \"%s\", veio \"%s\"\n", \
        __FILE__, __LINE__, (expect), _t ? _t : "(null)"); check_failures++; } free(_t); } while (0)
#define CHECK_DONE() do { if (check_failures) { fprintf(stderr, "%d falha(s)\n", check_failures); return 1; } \
    printf("ok\n"); return 0; } while (0)
#endif
