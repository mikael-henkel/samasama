# SNAM no SolidCraft: massa e volume exatos

O SolidCraft é um CAD paramétrico de código aberto em Rust, com o kernel
B-rep `solidcore` (porte do SMLib). Hoje o volume, o centro de massa e os
momentos de inércia saem de um integrador numérico (Gauss-Kronrod adaptativo).
A própria documentação do kernel diz que o resultado é **"estimado, não
provado"**, e a precisão mais fina que ele aceita é 1e-8.

O crate `solidcore-exact` calcula as mesmas grandezas de forma exata para
sólidos cujas faces são planas e cujas arestas são retas. É o subconjunto do
SNAM que esse problema precisa, portado para Rust. Não usa `unsafe`, que o
kernel proíbe, e só depende de `solidcore-record`.

## Como funciona

- Todo `f64` é um racional diádico `m·2^e`. Com uma escala comum `2^E`, cada
  vértice vira um ponto de coordenadas inteiras. A escala é escolhida pelo menor
  bit de todas as coordenadas, e o sólido é transladado por um inteiro para
  perto da origem.
- Cada face é dividida num leque de triângulos a partir do primeiro vértice.
  Cada triângulo forma um tetraedro com a origem, e o teorema da divergência dá
  volume, primeiro momento e segundos momentos como polinômios inteiros
  divididos por 6, 24 e 120.
- As somas rodam em inteiros de largura fixa na pilha (`Wide<N>`, 192 a 2048
  bits). A largura é escolhida por um orçamento de bits, então nenhum termo
  transborda.
- No fim, centróide e momentos centroidais viram uma fração exata. Cada número
  é arredondado **uma vez** para o `f64` mais próximo, com empate para par.
- A área precisa de raiz quadrada. Cada face tem a raiz limitada por baixo e por
  cima com 62 bits (256 se precisar). Se os dois limites arredondam para o mesmo
  `f64`, a área sai corretamente arredondada (`area_correctly_rounded`). Caso
  contrário, o erro fica dentro de 1 ulp.
- `planar` diz, de forma exata, se os vértices de cada face são coplanares.
  - Se são, os números são exatamente os do poliedro.
  - Num sólido girado, o arredondamento dos cantos tira os vértices do plano por
    1 ulp. Aí os números são os do fechamento determinístico pelo leque, que
    difere de qualquer outro fechamento na ordem desse mesmo arredondamento.

Cilindros, furos redondos e NURBS ainda são recusados (`Refusal::NotPlanar` /
`NotStraight`). O caminho exato não substitui o integrador; ele cobre os casos
planos.

## Resultados (`examples/compare.rs`)

O kernel roda a `mass_properties(1e-8)`, a precisão mais fina que ele aceita.
"ulp" é a distância do resultado do kernel até o valor exato arredondado.
Tempos medidos em VM de 4 núcleos, média de 50 repetições; o caminho exato lê
o record e não conta o `to_record`.

| peça | faces | volume ulp | centróide ulp | momentos ulp | área ulp | kernel µs | exato µs |
|---|---:|---:|---:|---:|---:|---:|---:|
| caixa 1×2×3 | 6 | 0 | 0 | 1 | 0 | 586 | 22 |
| caixa 0,7×1,3×2,9 | 6 | 1 | 1 | 3 | 0 | 595 | 48 |
| caixa longe (1e5 mm) | 6 | **2938** | 0 | **3151** | **800** | 651 | 40 |
| chapa 1000×1000×0,01 | 6 | 0 | 0 | 1 | 0 | 587 | 40 |
| bolsão | 11 | 0 | 0 | 2 | 0 | 1376 | 66 |
| bolsão longe (1e6 mm) | 11 | 0 | 0 | **49204** | 0 | 1011 | 44 |
| união coplanar | 6 | 0 | 0 | 1 | 0 | 647 | 36 |
| rasgo passante | 12 | 0 | 0 | 3 | 0 | 1714 | 43 |
| escada (6 caixas) | 16 | 0 | 1 | 3 | 0 | 3015 | 89 |
| pente (40 rasgos) | 166 | 6 | 3 | 14 | 3 | 34188 | 535 |
| caixas giradas (6) | 6 | 24–91 | 1–2 | 44–245 | 5–47 | 930–2507 | 47–78 |
| bolsões girados (6) | 11 | 0–4 | 1–6 | 1–7 | 0–2 | 1111–1846 | 50–74 |

- Precisão:
  - O caminho exato acerta o bit em tudo.
  - O kernel erra até 49 mil ulps nos momentos de inércia de uma peça longe da
    origem, que é só o mesmo bolsão transladado. A diferença relativa ainda é
    pequena (cerca de 1e-11), mas o resultado muda com a posição da peça.
  - No exato, transladar por um valor exato não muda os momentos em nenhum bit.
    Isso tem teste.
- Velocidade:
  - O exato é de 12 a 64 vezes mais rápido que o integrador nessas peças. No
    pente de 166 faces, 0,53 ms contra 34 ms.
  - Mesmo somando o `to_record` (7,3 ms no pente), ainda fica 4 vezes mais
    rápido. Integrado ao kernel, leria o B-rep direto, sem esse custo.

## Conferência independente

`check.py` refaz tudo em Python com `fractions.Fraction`, a partir do record
JSON. Usa outra origem de referência (o primeiro vértice em vez da origem
transladada) e outra implementação das fórmulas. A área é conferida com
`decimal` a 90 dígitos. Nas 21 peças: **0 diferenças** em volume, centróide,
momentos, produtos e área.

## Como rodar

Contra o SolidCraft em `6030727` (tangency-labs/solidcraft):

```sh
git clone https://github.com/tangency-labs/solidcraft.git && cd solidcraft
git checkout 603072707561f3df0385061afdc5f602f43c4ddc
cp -r <samasama>/integrations/solidcraft/solidcore-exact solidcore/crates/
git apply <samasama>/integrations/solidcraft/solidcore-workspace.patch
cd solidcore
cargo test --profile goldens -p solidcore-exact
cargo clippy -p solidcore-exact --all-targets        # limpo com os lints do workspace
mkdir -p /tmp/dump
cargo run --profile goldens -p solidcore-exact --example compare /tmp/dump
python3 -I <samasama>/integrations/solidcraft/check.py /tmp/dump
```

## Próximos passos

- Ler o `Brep` do kernel direto, sem `to_record`, e oferecer como caminho rápido
  em `Body::mass_properties` quando todas as faces forem planas.
- Furos e cilindros: o volume de um prisma com arcos inteiros é `a + b·π` com
  `a`, `b` racionais exatos. Isso cabe no SNAM com π simbólico e só arredonda no
  fim.
- Usar os mesmos inteiros exatos nos predicados planos dos booleanos, onde mora
  o bug das caixas coplanares (#22139).
