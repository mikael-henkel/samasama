# SNAM "equação" — o número como ponto

> A equação define o símbolo. Os inteiros fazem as contas. O intervalo decide
> o arredondamento.

Esta versão troca o núcleo do SNAM mantendo a API pública (`snam_num_*`,
`snam_ir_*`, geometria). Os testes, benchmarks e o fuzzing da versão anterior
rodam contra as duas.

## 1. O número é um ponto numa grade

Um `snam_num` é

    x = (a₁·b₁ + a₂·b₂ + … + aₙ·bₙ) / D

- `bᵢ` são os **eixos** (elementos de base): produtos de símbolos, como
  `1`, `√2`, `√2·√3`, `∛5`, `π²·e⁻¹`.
- `aᵢ` são as **coordenadas**: inteiros.
- `D` é **um** denominador comum, positivo, com `mdc(D, a₁, …, aₙ) = 1`.

Somar é somar pontos. Multiplicar é uma função de **segundo grau** das
coordenadas: `(a + b√2)(c + d√2) = (ac + 2bd) + (ad + bc)√2`. O valor real só
aparece no fim, quando o ponto é projetado na reta (produto escalar com os
valores dos eixos) e arredondado uma vez.

Enquanto tudo cabe em 64 bits as coordenadas ficam em `int64_t` (contas em
`__int128`); quando estoura, o número inteiro passa para GMP.

## 2. Cada símbolo é definido por uma equação

| Símbolo | Equação | Como o valor é calculado |
|---|---|---|
| `p^(k/n)` (raízes reais de primos, n divide 60) | `xⁿ − pᵏ = 0` | raiz inteira exata (`mpz_root`) |
| gerador algébrico do usuário (ex.: número plástico) | polinômio mônico inteiro + intervalo isolante | Newton em ponto fixo, conferido por sinal |
| π | série de Chudnovsky | *binary splitting* com cota de erro rigorosa |
| e | `Σ 1/k!` | *binary splitting* |
| ln 2 | `2·atanh(1/3)` | *binary splitting* |

**Radicais.** Qualquer raiz real positiva de um racional se fatora em primos:
`√12 = 2·√3`, `∛54 = 3·∛2`. O expoente de cada primo é guardado em sextagésimos
(`√p = p^(30/60)`, `∛p = p^(20/60)`), então quadradas, cúbicas, quartas,
quintas, sextas… convivem no mesmo número. O teorema de Besicovitch garante que
esses produtos de radicais de primos distintos são linearmente independentes
sobre Q: a forma é canônica e a igualdade é só comparar coordenadas.

**Geradores por equação.** `snam_sym_algebraic` registra a raiz real de um
polinômio mônico de coeficientes inteiros, por exemplo `x³ − x − 1` (o número
plástico ρ). A redução usa a própria equação: `ρ³ = ρ + 1`. O registro confere
que o polinômio não tem fator repetido, que o intervalo isola exatamente uma
raiz (Sturm) e que ele é irredutível (testado módulo primos). Supõe-se que
geradores diferentes sejam independentes entre si (ver riscos).

**Transcendentes.** π, e e ln 2 são símbolos formais independentes, com
expoentes inteiros (inclusive negativos), como antes. Ninguém sabe provar que
π + e é irracional. A independência continua sendo uma hipótese (risco R2).

## 3. Arredondamento que não falha para algébricos

A projeção para `double`/`float` tem três camadas:

1. **Rápida (double-double).** Cada eixo tem o valor guardado em cache como
   double-double. O ponto é projetado com uma cota de erro rigorosa. Se o
   intervalo cabe inteiro num único `double`, acabou. Só no modo
   `FE_TONEAREST`.
2. **Intervalo inteiro (Ziv).** Valores dos eixos em ponto fixo (`mpz`, piso e
   teto), precisão escolhida a partir da magnitude estimada e dobrada se
   preciso. Independe do modo de arredondamento do chamador.
3. **Cota de separação.** Se só há símbolos algébricos, `x − m` (com `m` a
   fronteira de arredondamento) é um número algébrico não nulo. Como
   `Σ aᵢbᵢ` é inteiro algébrico, `|N(Σ aᵢbᵢ)| ≥ 1`, o que dá
   `|x − m| ≥ 1/(D·M^(d−1))`, com `M` uma cota dos conjugados e `d` o grau.
   Portanto existe uma precisão finita, calculável de antemão, em que o
   intervalo **tem** que decidir. Para números algébricos `SNAM_EPREC` deixou
   de existir; ele só sobra quando há π, e ou ln 2.

## 4. Código gerado: coordenadas inteiras, projeção única

`snam_ir_emit_c_ratio` continua igual para programas racionais (os arquivos
dourados batem byte a byte). Quando as constantes têm raízes quadradas,
o emissor gera uma coordenada inteira por eixo (`1, √2, √3, √6…`) com a mesma
análise de faixas da versão racional: soma é soma de coordenadas, produto é a
convolução XOR das máscaras (`√2·√6 = 2·√3`), e a faixa exata de cada
coordenada escolhe `int64_t`, `__int128` ou a recusa (`SNAM_ERANGE`). Só a
saída é projetada, por `snam/rt_alg.h`, com uma tabela por denominador:

1. **Estimativa double-double.** `x = Σ aᵢ·(√cᵢ/D)`, cada constante guardada
   como `bh + bl`. Coordenadas com menos de 26 bits usam `bh` já partido em
   27 + 26 bits, e os produtos saem exatos sem FMA. A cota de erro, calculada
   pelo emissor e arredondada para cima, entra no código como constante. Se o
   intervalo cabe num único `double` (o caso comum), acabou.
2. **Decisão exata.** Perto de uma fronteira de arredondamento, compara `x`
   com candidatos e pontos médios sem erro nenhum: o sinal de `A + B√p` é
   `sinal(A)` se os dois concordam, senão `sinal(A)·sinal(A² − p·B²)`,
   recursivamente para os outros primos, com inteiros de até 176 palavras.
   A busca anda sobre as chaves inteiras monótonas dos `double`.

Nada de GMP nem MPFR no código gerado. `-DSNAM_RT_ALG_EXACT_ONLY` força o
caminho exato (os testes rodam as duas versões).

**Mudança de comportamento:** na versão anterior, `x·√2` no modo racional
dava `SNAM_ENOTREPR`; agora gera código algébrico. π, e e ln 2 continuam
recusados nesse modo.

## 5. Riscos e limites

- R2: π, e, ln 2 e os geradores do usuário são tratados como independentes.
  Para radicais de primos isso é teorema; para os demais é hipótese.
- Até 5 fatores radicais/geradores distintos por eixo, primos menores que
  65536, ordens de raiz que dividem 60, geradores de grau até 16.
- `1/(1+π)` continua sem forma canônica (`SNAM_ENOTREPR`).
- O registro de geradores do usuário é global: registre antes de abrir threads.
  Os caches de constantes são por thread.
- Modo algébrico do emissor: só raízes quadradas, até 3 primos distintos no
  programa, denominador de até 126 bits e coordenadas que caibam em 128 bits.
- O núcleo novo tem cerca do dobro de linhas de C da versão anterior
  (5,5 mil contra 2,5 mil em `src/` e `include/`).

## 6. Contra a versão anterior

Mesma máquina, builds Release, mesmos programas de benchmark (mediana de 7,
fixados num núcleo).

| `bench_num` | anterior | nova | |
|---|---:|---:|---:|
| conjugados | 65,9 ns | 34,4 ns | 1,9× |
| inverso | 734 ns | 206 ns | 3,6× |
| grade exata n=5 | 386 ns | 298 ns | 1,3× |
| explosão 12 | 36,5 µs | 12,2 µs | 3,0× |
| arredonda f64 | 1202 ns | 71,6 ns | 16,8× |

- Carga mista do fuzzer (100 mil expressões, `tools/cruzado.c`): 1,27 s
  contra 0,80 s.
- Código gerado racional (`bench_conj`, `bench_mesh`, `bench_rt`): igual nas
  duas, como esperado (o C emitido é o mesmo byte a byte).
- Cancelamento extremo (`tools/cancelamento.c`, `(√2 − 1)^k·2^m`): a versão
  anterior responde `SNAM_EPREC` a partir de k = 20000; a nova arredonda
  sempre, e os valores batem com o MPFR a 200 mil bits.
- Rotação de 15° de uma grade equilátera (`bench_alg`, entradas até 2²⁰):
  f64 estrito 1,03 ns/ponto com 4510 de 8192 coordenadas corretas; modo
  algébrico 12,1 ns/ponto com 8192 de 8192.

**Mesmas respostas.** `tools/cruzado.c` compila contra cada versão e imprime,
para cada expressão do gerador do fuzzer, o status, o texto exato e o
`double`/`float` em `FE_TONEAREST` e `FE_UPWARD`. Em 690 mil expressões, as
saídas são idênticas linha a linha:

```sh
cc -O2 -std=c11 -D_POSIX_C_SOURCE=199309L -I <repo>/include tools/cruzado.c \
   <build>/libsnam.a -lgmp -lm -o cruzado     # (+ libmpfr na versão anterior)
./cruzado 100000 <semente> > saida.txt
```

**Verificação.** 16 testes passam com gcc, clang (`-Werror`) e ASan + UBSan;
11 sem MPFR. Fuzzing: mais de 1,4 milhão de expressões no modo antigo e
157 mil com radicais, ln 2 e o número plástico, sem achados nem casos
inconclusivos; `fuzz_emit` compilou 539 programas aleatórios no modo
algébrico (gcc e clang, caminho rápido e exato), todos bit a bit iguais à
biblioteca.

## 7. Contra o ponto flutuante e o MPFR

`bench_padrao` compara com float, double, long double (80 bits) e
`__float128`; `bench_mpfr` compara com o MPFR de 53 a 4096 bits e confere as
respostas do SNAM com ele (20000 bits). Resumo de uma rodada:

| teste | double | `__float128` | MPFR 4096 bits | SNAM |
|---|---|---|---|---|
| 10 igualdades verdadeiras (√2·√2 = 2…) | 3 confirmadas | 6 | 7 | 10 |
| `(a + b√2)(a − b√2) = a² − 2b²`, 1 milhão de sorteios | erra 65% | erra 68% | — | erra 0% |
| recorrência `x(k+1) = x(k−1) − 2x(k)`: vira lixo no passo | 22 | 46 | 1613 | nunca |
| três pontos de `y = √2·x`: diz alinhados | 41% | 41% | 41% | 100% |
| grade girada 15°: resultados corretos | 4510/8192 | 8192/8192 | 8192/8192 | 8192/8192 |
| grade girada 15°: ns por ponto | 1,5 | 193 | — (113 bits: 231) | 12 (gerado) |

Mais bits só adiam o problema: na recorrência o erro cresce como
`(1 + √2)^(2k)`, então cada passo consome ~2,5 bits, e a precisão necessária
precisa ser conhecida de antemão. O que o SNAM não faz e o MPFR faz: funções
de argumento qualquer (`sen 1`, `exp 0,3`, `log 7`), que não têm forma exata
na representação.

## 8. Contra o FLINT (conta exata)

`bench_flint` repete os testes com o FLINT 3.6 nos seus três modos exatos:
`nf` (corpo de números fixado pelo usuário: mais rápido, mas sem valor real),
`qqbar` (algébrico qualquer) e `ca` (Calcium). Todos acertam tudo, e os
`double` do FLINT (obtidos com intervalos e precisão dobrando) batem com os do
SNAM. Tempos de uma rodada:

| teste | SNAM | FLINT nf | FLINT qqbar | FLINT ca |
|---|---:|---:|---:|---:|
| `(a + b√2)(a − b√2) = a² − 2b²` | 205 ns | 76 ns | 9,2 µs | 128 ns |
| recorrência, 2000 passos | 1,6 ms | 0,19 ms | 873 ms | 0,40 ms |
| `(√2 − 1)^30000·2^38146` em double | 1,7 ms | — | 75 ms | 69 µs |
| girar 15° (Q(√2, √3)), por passo | 392 ns | 695 ns | 150 µs | 7,6 µs |
| colinearidade, por teste | 293 ns | 169 ns | 20,8 µs | 206 ns |
| grade girada, por ponto em double | 871 ns (gerado: 12 ns) | — | 816 µs | 270 µs |

- O SNAM ganha quando o resultado precisa virar `double` (300× o `ca`, e o
  código gerado 20000×) e com mais de uma raiz (Q(√2, √3)).
- O FLINT ganha em contas longas com coeficientes grandes (recorrência,
  potências altas): o modo grande do SNAM (`add_scaled`, `mul_big`) aloca e
  copia demais, e o arredondamento de coeficientes enormes é 25× mais lento
  que o do `ca`.
- O FLINT faz muito mais: complexos, algébricos de qualquer grau, e o `ca`
  decide igualdades com π, e, log, exp e funções trigonométricas.

## 9. A mistura: o que veio do FLINT e o que ficou do SNAM

Lendo o código do FLINT (`nf_elem`, `ca`) e medindo conta a conta:

**O que o FLINT faz certo**

- *Layout fixo por corpo.* Um elemento de Q(√p) é `num[3] + den`: soma e
  produto são contas em linha reta sobre posições, sem chaves nem ordenação.
- *Nada de alocar a cada conta.* `fmpz_add(a, b, c)` funciona com `a`
  apelidando `b` ou `c`; os inteiros grandes reaproveitam a memória.
- *Só o trabalho necessário.* Denominadores iguais somam sem escala; mdc só
  quando o denominador não é 1; quadrado tem fórmula própria; produto
  quadrático em 3 multiplicações (Karatsuba).
- *Valor sem cancelamento.* O `ca` guarda potências grandes como símbolo
  (`x^30000`) e calcula o valor com intervalos, sem nunca formar os
  coeficientes que se cancelam.

**O que o SNAM faz certo (e fica)**

- Base de radicais de primos escolhida sozinha: não é preciso declarar o
  corpo (o `nf` exige), e várias raízes convivem numa convolução por XOR
  (o `ca` cai em frações de polinômios em várias variáveis, 20× mais lento).
- Forma canônica sempre: a igualdade é sempre decidida (o `ca` às vezes
  responde "não sei"; o `qqbar` decide, mas paga polinômio mínimo a cada
  conta, 25–1000× mais lento).
- Arredondamento correto com garantia, rápido no caso comum, e código
  gerado sem GMP.

**O que entra nesta versão**

1. Núcleo denso também no modo grande: números só com raízes quadradas de
   até 3 primos viram um vetor fixo de `mpz` (como o `nf`), com Karatsuba no
   caso quadrático, fórmula de quadrado e inverso por conjugados.
2. Soma grande sem número temporário, sem escala quando os denominadores são
   iguais, com rascunho por thread que troca de lugar com o resultado
   (`mpz_swap`): a memória circula em vez de ser alocada.
3. Valor sem cancelamento, do jeito do SNAM: em vez de guardar `x^n` como
   símbolo (o que custaria a igualdade decidida), quando o intervalo mostra
   cancelamento grande o arredondamento usa `x = N/(D·y)`, com `y` o produto
   dos outros conjugados e `N` a norma (inteira, exata). Para Q(√p), `y` não
   tem cancelamento nenhum, e bastam ~128 bits em vez de ~2,5 bits por passo.

**O que fica de fora, de propósito:** potências simbólicas (quebram a forma
canônica) e polinômio mínimo como representação (lento). Coeficientes
pequenos/grandes um a um, como o `fmpz`, ficam para depois (ver a segunda
rodada abaixo).

**Resultado** (mesma máquina, `bench/comparativo.sh`, 2026-12-10):

| conta | SNAM antes da mistura | SNAM agora | FLINT nf | FLINT ca |
|---|---|---|---|---|
| recorrência, 200 passos | 116 µs | 42 µs | 15 µs | 60 µs |
| recorrência, 2000 passos | 1,6 ms | 0,31 ms | 0,20 ms | 0,40 ms |
| girar 15°, por passo | 392 ns | 347 ns | 716 ns | 7,7 µs |
| soma, 38 mil bits | 2,9 µs | 0,50 µs | 0,46 µs | 2,2 µs |
| produto, 38 mil bits | 202 µs | 161 µs | 207 µs | 2 µs (símbolo) |
| quadrado, 38 mil bits | 202 µs | 122 µs | 170 µs | — |
| para double, 1000 bits | 14 µs | 2,1 µs | — | 26 µs |
| para double, 38 mil bits com cancelamento | 4,0 ms | 80 µs | — | 0,9 µs (símbolo) |

O SNAM agora ganha do `ca` em tudo o que é exato de verdade e empata com o
`nf` nos números grandes, sem pedir que se declare o corpo. O `ca` só ganha
onde guarda `x^n` como símbolo.

**Segunda rodada: números pequenos.** Depois da mistura o `nf` ainda era uns
2× mais rápido com números de até 57 bits. A suspeita era o armazenamento
(o `fmpz` guarda cada coordenada pequena dentro da própria palavra), mas a
medição mostrou outra coisa: esses números já moram em `int64` no SNAM. O
tempo ia para o que cerca a conta (montar a base de primos, ordenar chaves,
checar estouro a cada produto, copiar operandos). Daí:

- soma com as mesmas chaves e o mesmo denominador (o caso de quem faz contas
  dentro de um corpo) vai posição a posição, em `int64` no modo pequeno e no
  próprio lugar (`mpz_add` com destino = operando) no grande;
- Q(√p), o caso mais comum, tem fórmula direta nos dois modos, sem montar
  base nem ordenar: (a0 + a1√p)(b0 + b1√p) = (a0b0 + p·a1b1) + (a0b1 + a1b0)√p;
  um único teste de tamanho no começo troca as checagens de estouro;
- o núcleo denso lê as coordenadas do operando por referência, sem copiar;
- a conferência de limites e a volta para o modo pequeno usam só funções
  inline do GMP (`mpz_size`), e 128 bits viram `mpz` escrevendo os dois
  limbs direto.

| conta (ns) | antes | agora | FLINT nf |
|---|---|---|---|
| soma, 25 bits | 22 | 10 | 13 |
| produto, 25 bits | 58 | 26 | 24 |
| quadrado, 57 bits | 99 | 41 | 40 |
| divisão, 25 bits | 189 | 149 | 1043 |
| produto, 127 bits | 164 | 122 | 99 |
| soma, 10^30 + √2 | 60 | 33 | 17 |
| produto, 10^30 + √2 | 153 | 103 | 54 |

Nos pequenos, o SNAM empata ou ganha. Nos médios (76–254 bits) ficou 1,2–1,3×
atrás. A distância que sobra (2×) é a da escala misturada, como 10^30 + √2:
aí sim é o armazenamento, porque no modo grande até as coordenadas pequenas
viram `mpz`. Guardar cada coordenada pequena ou grande uma a uma resolveria,
mas mexe em todos os módulos que leem coordenadas (o arredondamento, os
símbolos, o emissor), para ganhar só nesse caso; ficou para quando ele
aparecer num uso de verdade.

Conferência: suítes com gcc, clang (-Werror), ASan e sem MPFR; `fuzz_diff`
com 1,9 milhão de expressões (normal, `eq` e ASan), 0 achados; `fuzz_emit`
com 150 programas; 400 mil expressões idênticas à versão anterior; e
`test_eq` ganhou casos de cancelamento em Q(√2), Q(√2, √3) e Q(√2, √3, √5)
conferidos com o MPFR.
