# samasama — SNAM (reconstrução em C)

> mano não sei tive uma ideia de umas repesentaçao "imaginarias" e tamo testando com a ia

Motor de aritmética simbólica exata + IR + gerador de código, em C11.

- **Números exatos** em Q(√2, √3)[π^±1, e^±1]. Coeficientes pequenos ficam
  em 64 bits (contas em `__int128`) e só passam para GMP quando estouram.
  Soma, subtração, multiplicação, divisão por qualquer algébrico não nulo e
  potências inteiras (inclusive negativas).
- **Projeção correta para f64/f32**: intervalos MPFR com precisão crescente
  (Ziv). O resultado segue o arredondamento para o mais próximo, com empate
  para o par. A projeção retorna `SNAM_EPREC` se o intervalo ainda for
  ambíguo no limite de precisão.
- **IR SSA** com dobra exata de constantes, reuso de nós, contração FMA
  controlada por política, interpretador exato e dois emissores de C:
  - f64 estrito (ou com FMA explícita);
  - **racional**: entradas inteiras com faixa declarada, numerador inteiro
    exato sobre denominador fixo e um único arredondamento no fim. Uma análise
    de intervalos prova que nada passa de 128 bits (senão o modo é recusado).
    O runtime fica em `include/snam/rt.h`, só cabeçalho. A conversão final
    usa double-double e confirma o resultado com uma conta inteira exata;
    compile com `-march=x86-64-v3` (ou `native`) para o caminho com FMA, que
    é cerca de 1,7× mais rápido nos numeradores de 64 bits.
    O código gerado também traz `nome_n(in, out, count)` para lotes.
  - e um emissor de **SPIR-V** (compute shader Vulkan) em f32 estrito.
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

## Do IR ao SPIR-V (GPU)

`snam_ir_emit_spirv` gera um compute shader SPIR-V 1.3 em float32, montado
direto em palavras, sem dependências. Toda operação sai com a decoração
`NoContraction`, para o driver não fundir mul+add em FMA nem reassociar, e o
módulo pede `RoundingModeRTE` (SPV_KHR_float_controls). As constantes, como
√3/2, 1/3 e π, são arredondadas uma vez para f32 no compilador. Com isso,
qualquer GPU que aceite o módulo produz os mesmos bits de
`snam_ir_eval_f32`, a referência na CPU.

Com `SNAM_SPV_GRID2D` o shader não lê buffer de entrada: (i, j) vêm do
`gl_GlobalInvocationID` e a posição é reconstruída na GPU pelo mapa afim
exato. Só a saída ocupa memória. O teste `vk_spirv` roda os shaders no
Vulkan (lavapipe no CI) e compara bit a bit com a CPU: 0 diferenças no modo
estrito. Para comparação, a versão sem `NoContraction` e sem RTE
(`SNAM_SPV_RELAXED`) muda cerca de 12% das coordenadas da grade triangular
no llvmpipe, porque o driver funde as operações em FMA.

## Geometria com buffers do chamador

As funções `snam_tri_vertex_count` e `snam_tri_index_count` informam as
capacidades em elementos. `snam_tri_write_f64_u32` preenche os buffers
reutilizáveis e retorna um status. O limite é nível 30 para contagens e
nível 16 para índices de 32 bits. É possível pedir só os vértices ou só os
índices.

## Dependências

- Compilador C11 (GCC ou Clang; MSVC via vcpkg)
- CMake ≥ 3.20
- GMP e MPFR
  - Debian/Ubuntu: `sudo apt install libgmp-dev libmpfr-dev`
  - macOS: `brew install gmp mpfr`
  - Windows: MSYS2 `pacman -S mingw-w64-ucrt-x86_64-{gcc,cmake,gmp,mpfr}`
- Opcional, para os testes de GPU: `spirv-tools` (spirv-val) e Vulkan
  (`libvulkan-dev`; sem GPU, `mesa-vulkan-drivers` traz o lavapipe)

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
./build/bench_terrain        # terreno em blocos: float32 xyz contra grade exata (0, 10 e 1000 km)

# fuzzing diferencial longo: 0 iterações = usa o tempo, aqui 15 min
./build-asan/fuzz_diff 0 <semente> 900
```

## Estrutura

```
include/snam/   API pública (num.h, ir.h, geo.h, status.h)
src/            núcleo: num.c (exato), round.c (f64/f32), ir.c, emit_c.c,
                emit_ratio.c, emit_spirv.c, geo.c
tools/          geradores usados no build (gen_conj.c)
tests/          testes unitários, A/B do código gerado contra a referência exata,
                golden/ com o C gerado esperado (determinismo)
bench/          benchmarks (malha A/B e núcleo exato; mediana de 7)
fuzz/           fuzzing diferencial: 64 bits vs GMP, núcleo vs MPFR, identidades
examples/       rascunhos da linguagem .snam
compiler/       front-end da linguagem (fase 3)
cmake/          FindGMP / FindMPFR
.github/        CI de Linux (GCC, Clang, ASan+UBSan)
```

## Regras de ponto flutuante

Todo o projeto compila com `-ffp-contract=off -fno-fast-math`. O GCC contrai
`a*b + c` em FMA por padrão, o que muda arredondamentos sem avisar. FMA só
existe quando o IR pede (`SNAM_FP_CONTRACT`), e aí sai como `fma()` explícito.
