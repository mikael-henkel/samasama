# samasama — SNAM (reconstrução em C)

> mano não sei tive uma ideia de umas repesentaçao "imaginarias" e tamo testando com a ia

Motor de aritmética simbólica exata + IR + gerador de código, em C11.

- **Números exatos como pontos**: `x = (a₁·b₁ + … + aₙ·bₙ)/D`, coordenadas
  inteiras `aᵢ` sobre eixos `bᵢ` e um denominador comum `D`. Os eixos são
  produtos de raízes reais de primos (`√`, `∛`, `⁴√`… qualquer ordem que divida
  60), de geradores algébricos definidos por uma equação (ex.: o número
  plástico, `x³ − x − 1 = 0`) e de π, e e ln 2 com expoentes inteiros.
  Coordenadas pequenas ficam em 64 bits (contas em `__int128`) e só passam para
  GMP quando estouram. Soma, subtração, multiplicação, divisão por qualquer
  algébrico não nulo e potências inteiras (inclusive negativas). As coordenadas
  são API pública (`snam_num_coord`, `snam_num_den`). Detalhes em
  [docs/EQUACAO.md](docs/EQUACAO.md).
- **Projeção correta para f64/f32**: double-double com cota de erro no caminho
  comum, intervalo inteiro com precisão crescente (Ziv) perto das fronteiras,
  tudo só com GMP. O resultado segue o arredondamento para o mais próximo, com
  empate para o par. Para números algébricos uma cota de separação garante que
  o intervalo sempre decide: `SNAM_EPREC` só pode aparecer com π, e ou ln 2.
- **IR SSA** com dobra exata de constantes, reuso de nós, contração FMA
  controlada por política, interpretador exato e emissores de C:
  - f64 estrito (ou com FMA explícita);
  - **racional**: entradas inteiras com faixa declarada, numerador inteiro
    exato sobre denominador fixo e um único arredondamento no fim. Uma análise
    de intervalos prova que nada passa de 128 bits (senão o modo é recusado).
    O runtime fica em `include/snam/rt.h`, só cabeçalho. A conversão final
    usa double-double e confirma o resultado com uma conta inteira exata;
    compile com `-march=x86-64-v3` (ou `native`) para o caminho com FMA, que
    é cerca de 1,7× mais rápido nos numeradores de 64 bits.
    O código gerado também traz `nome_n(in, out, count)` para lotes.
  - **algébrico**: o mesmo `snam_ir_emit_c_ratio`, quando as constantes têm
    raízes quadradas (até 3 primos distintos, ex.: `√2, √3, √6`). Cada nó vira
    uma coordenada inteira por eixo, com a mesma análise de faixas; só a saída
    é projetada, por `include/snam/rt_alg.h` (só cabeçalho, sem GMP). Resultado
    correto bit a bit: double-double com cota de erro e, perto de uma
    fronteira, decisão exata pelo sinal de `A + B√p` com inteiros de várias
    palavras.
- **Geometria**: grades triangulares, triângulo equilátero exato, mapas afins
  exatos e geração f64 por cantos.

A linguagem (`.snam`) vem por cima do IR, na fase 3. Veja `examples/` e `compiler/`.

## Do IR ao código C

O interpretador exato e os dois emissores usam a mesma análise de
alcançabilidade a partir das saídas do grafo. No modo racional, a faixa de
cada entrada viva faz parte do contrato do código gerado. O chamador deve
fornecer entradas nessas faixas e executar a projeção no modo de
arredondamento `FE_TONEAREST`.

O gerador pode especializar o lote de uma expressão afim racional com
uma entrada e uma saída. Quando o numerador é `a*x+b`, com `a` entre 1 e
`INT32_MAX`, `b` com magnitude de até 63 bits e denominador de até 2^53,
o gerador verifica se o módulo do resultado fica abaixo de 2^52 na faixa
declarada. Nesses casos, o lote usa AVX2 e FMA em CPUs x86-64 compatíveis. Os
quatro numeradores são calculados como inteiros exatos. A projeção usa
divisão vetorial para operandos exatos em `f64` ou confirma a estimativa
de cada via com aritmética inteira. Fronteiras de arredondamento podem
voltar ao escalar por via. A sobra de até três elementos é escalar.
Para forçar a versão escalar, compile com `-DSNAM_RT_DISABLE_SIMD4`.

## Geometria com buffers do chamador

As funções `snam_tri_vertex_count` e `snam_tri_index_count` informam as
capacidades em elementos. `snam_tri_write_f64_u32` preenche os buffers
reutilizáveis e retorna um status. O limite é nível 30 para contagens e
nível 16 para índices de 32 bits. É possível pedir só os vértices ou só os
índices.

## Dependências

- Compilador C11 (GCC ou Clang; MSVC via vcpkg)
- CMake ≥ 3.20
- GMP (a biblioteca só depende dela)
- MPFR, opcional: referência independente nos testes `round`, `rt`, `eq` e no
  `fuzz_diff`. Sem ele esses alvos não são criados.
  - Debian/Ubuntu: `sudo apt install libgmp-dev libmpfr-dev`
  - macOS: `brew install gmp mpfr`
  - Windows: MSYS2 `pacman -S mingw-w64-ucrt-x86_64-{gcc,cmake,gmp,mpfr}`

## Build e testes

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure

# com sanitizers (use sempre antes de commitar mudanças no núcleo)
cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=Debug -DSNAM_SANITIZE=ON
cmake --build build-asan -j && ctest --test-dir build-asan

./build/bench_mesh 10
./build/bench_num            # núcleo exato (--json para máquina)
./build/bench_conj           # conjugados: ingênuo, f64 estrito, racional e controle manual
./build/bench_rt             # mesma projeção racional, escalar e SIMD em lotes
./build/bench_alg            # rotação de 15° exata: libm, f64 estrito e modo algébrico
./build/bench_padrao         # SNAM contra float, double, long double e __float128
./build/bench_mpfr           # SNAM contra o MPFR em várias precisões (precisa do MPFR)
./build/bench_flint          # SNAM contra o FLINT exato (nf, qqbar, ca); configure com
                             # -DCMAKE_PREFIX_PATH=<instalação do FLINT 3>

# roteiro padrão de comparativos: um comando compila e roda tudo acima contra
# o computador comum, o MPFR, o FLINT e a versão anterior, e salva o resultado
# em bench/resultados/AAAA-MM-DD_HHMM.txt (e ultimo.txt). Acha sozinho
# ../.mpfr-local, ../.flint-local e ../samasama; troque com MPFR_PREFIX,
# FLINT_PREFIX e SNAM_ANTIGO.
bench/comparativo.sh

# fuzzing diferencial longo: 0 iterações = usa o tempo, aqui 15 min
./build-asan/fuzz_diff 0 <semente> 900
./build-asan/fuzz_diff 0 <semente> 900 eq   # com radicais, ln 2 e o número plástico

# emissor: gera programas aleatórios, compila o C e compara bit a bit
fuzz/fuzz_emit.sh build 300
```

## Estrutura

```
include/snam/   API pública (num.h, ir.h, geo.h, status.h) e runtimes só cabeçalho
                do código gerado (rt.h, rt_simd.h, rt_alg.h)
src/            núcleo: num.c (pontos exatos), sym.c (símbolos e equações),
                inv.c (inverso), quad.c (núcleo denso de raízes quadradas),
                round.c (f64/f32), ir.c, emit_c.c, emit_ratio.c, emit_alg.c, geo.c
tools/          geradores usados no build (gen_conj.c, gen_alg.c) e ferramentas
                de comparação entre versões (cruzado.c, cancelamento.c)
tests/          testes unitários, A/B do código gerado contra a referência exata,
                golden/ com o C gerado esperado (determinismo)
bench/          benchmarks (malha A/B, núcleo exato, conjugados, modo algébrico,
                contra float/MPFR/FLINT), comparativo.sh e resultados/
fuzz/           fuzzing diferencial: 64 bits vs GMP, núcleo vs MPFR, identidades,
                e o emissor contra a biblioteca
docs/           EQUACAO.md: o desenho do núcleo
examples/       rascunhos da linguagem .snam
compiler/       front-end da linguagem (fase 3)
cmake/          FindGMP / FindMPFR
.github/        CI de Linux (GCC, Clang, ASan+UBSan)
```

## Regras de ponto flutuante

Todo o projeto compila com `-ffp-contract=off -fno-fast-math`. O GCC contrai
`a*b + c` em FMA por padrão, o que muda arredondamentos sem avisar. FMA só
existe quando o IR pede (`SNAM_FP_CONTRACT`), e aí sai como `fma()` explícito.
