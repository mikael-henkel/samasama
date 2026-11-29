/* Compilado com as mesmas flags do projeto. Se o compilador fundir a*b + c
   em FMA, o resultado muda e test_fp_contract falha. */
double snam_probe_mul_add(double a, double b, double c) { return a * b + c; }
