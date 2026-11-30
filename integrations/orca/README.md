# SNAM no OrcaSlicer: corte exato dos triângulos

Primeira integração do SNAM no OrcaSlicer: a etapa em que cada triângulo da
malha é cortado pelos planos de camada (`slice_facet` em
`TriangleMeshSlicer.cpp`). O resto do Orca não muda: o encadeamento dos
segmentos em polígonos, o Clipper, os perímetros, o preenchimento e o arc
fitting continuam como estão.

## Como o Orca fatia hoje

1. `transform_mesh_vertices_for_slicing` aplica a transformação do objeto
   (posição, giro e escala, em `double`) depois de convertê-la para
   **float32**. XY já saem multiplicados por 10⁶ (1 unidade = 1 nm) e são
   guardados em float32. Perto de 100 mm, o float32 só representa múltiplos
   de 8 nm.
2. `slice_facet` decide se cada vértice está abaixo, acima ou em cima do
   plano comparando floats. Para cada aresta que atravessa o plano,
   interpola o ponto em `double` e arredonda para nanômetro.
3. `make_loops` encadeia os segmentos pelos índices de vértice e de aresta,
   não pelas coordenadas. Por isso a topologia já é robusta: o mesmo ponto
   sai igual nas duas faces vizinhas.

O erro vem dos passos 1 e 2. Num triângulo quase paralelo ao plano, um erro
pequeno em Z vira um erro grande em XY.

## O que muda

`snam_slice.c` refaz os passos 1 e 2 tomando as entradas como números
racionais exatos: vértices em float, transformação em double e alturas das
camadas em float.

- O vértice transformado é `X = 10⁶·(m₀·v + t₀)`, sem arredondar.
- O lado do plano é decidido de forma exata, inclusive quando o vértice
  está exatamente no plano.
- Cada ponto de corte é arredondado **uma vez** para o nanômetro mais
  próximo, com empate para cima (`floor(x + 0.5)`, como o Orca).
- O caminho rápido calcula em `double` com uma cota de erro rigorosa.
  Quando a cota não basta (vértice no plano, ponto a meio caminho entre dois
  inteiros), o valor é refeito com os racionais exatos do SNAM
  (`snam_num`). Isso acontece em 0 a 2,6% das decisões.
- O resultado não depende do compilador, das flags nem da CPU.

`test_slice` confere o filtro contra o caminho 100% exato: 1,8 milhão de
cortes em malhas aleatórias com metade dos vértices em cima dos planos, sem
nenhuma diferença (o ctest roda uma versão curta).

## Resultados (`bench_slice`)

São 10 modelos de teste do próprio Orca (`tests/data`, a torre de temperatura de
`resources/calib` e o `Prusa.stl`) e 2 sintéticos. Cada um foi testado em 4
posições: centrado, girado 30° em Z, escala 1,13 e inclinado 17° em X. O
objeto é sempre centrado em XY e apoiado em z = 0, como o Orca faz. As camadas
têm 0,2 mm. A saída completa está em [resultados.md](resultados.md).

| modelo | faces | segmentos (4 posições) | pontas ≠ do exato | desvio máx | builds do Orca com/sem FMA: pontas ≠ | tempo Orca → exato |
|---|---:|---:|---:|---:|---:|---:|
| escada (CAD em z=−5) | 480 | 32159 | 65–85% | 12 nm | 4092 | 1,4 → 4,7 ms |
| cilindro 256 lados | 1024 | 107926 | 24–38% | 14 nm | 11102 | 4,0 → 10,4 ms |
| 20mm_cube.obj | 12 | 3446 | 0–58% | 2 nm | 542 | 0,1 → 0,2 ms |
| pyramid.obj | 6 | 3357 | 0–31% | 2 nm | 0 | 0,1 → 0,2 ms |
| sloping_hole.obj | 136 | 15515 | 11–60% | 9 nm | 3456 | 0,4 → 1,3 ms |
| overhang.obj | 118 | 6647 | 100% | 205 nm | 2014 | 0,2 → 0,9 ms |
| bridge.obj | 28 | 2544 | 0–98% | 15 nm | 236 | 0,1 → 0,3 ms |
| ipadstand.obj | 56 | 9978 | 90–100% | 48 nm | 2420 | 0,2 → 0,7 ms |
| extruder_idler.obj | 3586 | 111925 | 89–100% | 427 nm | 49628 | 4,2 → 9,2 ms |
| frog_legs.obj | 18334 | 73395 | 93–100% | 229 nm | 13102 | 5,0 → 24,2 ms |
| belt_temp_tower_230_190.stl | 5720 | 460097 | 98–100% | **17126 nm** | 132992 | 15,4 → 42,0 ms |
| Prusa.stl | 614 | 11742 | 87–92% | 98 nm | 2112 | 0,4 → 2,8 ms |

O que os números dizem:

- **Geometria.** Na maioria das peças, o Orca fica a menos de 0,5 µm do
  exato. O pior caso é a torre de temperatura para impressora de esteira
  inclinada 17°. Ela é longa, e uma face quase paralela ao plano de corte
  leva o erro a **17 µm**. Isso já é da ordem da resolução de um motor de
  passo. Mesmo assim, fica bem abaixo da largura de uma linha de 0,4 mm.
- **Determinismo.** O mesmo código do Orca compilado com FMA
  (`-march=x86-64-v3`, que é o que acontece com `-march=native` ou no ARM) gera
  milhares de pontos diferentes do build sem FMA. O hash da saída também
  muda entre um build GCC e um Clang com `-march=native`. O caminho exato dá o mesmo hash (`96eaae110bad526c`) com
  GCC `-O3` e com Clang `-march=native`. Ou seja: o mesmo arquivo fatiado em
  outro computador dá as mesmas camadas.
- **Topologia.** Os segmentos e os índices só mudam quando um vértice cai
  quase em cima de um plano. A "escada" simula um CAD que exportou o modelo
  em z = −5 com degraus em múltiplos de 0,2 mm. Depois de erguido 5 mm, o
  float32 arredonda alguns topos de degrau exatamente para o plano. O valor
  exato fica 0,1 a 0,2 µm acima ou abaixo. Num degrau, o Orca inclui o topo
  na camada e o exato não, ou o contrário. Os dois são válidos (o degrau
  está a meio caminho da camada). A diferença é que o exato decide sempre
  igual.
- **Custo.** Somando tudo, essa etapa leva cerca de 3× o tempo (31 → 97 ms,
  uma thread). No Orca ela é só o começo do fatiamento: perímetros,
  preenchimento e G-code levam bem mais. Mas eu não medi o tempo total.

Os segmentos de comprimento zero (o FIXME do `slice_facet`) também aparecem
no exato. Isso acontece quando dois cortes caem no mesmo nanômetro. O
`make_loops` já lida com eles.

### Conferência dentro do Orca

`check_orca.sh` compila o `slice_mesh()` real do Orca com o patch, junto com
o `make_loops` e os polígonos. Não compila o Orca inteiro. Resultado:

| modelo | posição | polígonos | pontos | área float | área SNAM |
|---|---|---:|---:|---:|---:|
| extruder_idler | erguido | 468 = 468 | 21196 = 21196 | 27157,426106 mm² | 27157,427385 mm² |
| extruder_idler | inclinado 17° | 452 = 452 | 22811 = 22811 | 27157,184234 mm² | 27157,186218 mm² |
| frog_legs | inclinado 17° | 173 = 173 | 16261 = 16261 | 6584,968231 mm² | 6584,969174 mm² |
| sloping_hole | inclinado 17° | 124 = 124 | 3128 = 3128 | 57950,093568 mm² | 57950,092121 mm² |
| ipadstand | inclinado 17° | 256 = 256 | 1247 = 1247 | 87883,791950 mm² | 87883,789720 mm² |

Os polígonos são os mesmos. As coordenadas mudam alguns nanômetros, e a área
somada de ~400 camadas muda na terceira casa decimal.

## O que não muda

- O patch troca só o `slice_mesh()` com vários planos, que é o usado no
  fatiamento normal (`PrintObjectSlice` → `slice_mesh_ex`). O corte em um
  plano só (`slice_mesh` com `plane_z`), as lajes (`slice_mesh_slabs`) e o
  `cut_mesh` continuam em float.
- `coplanar_edges` continua com a tolerância de 1 nm. Ela existe porque o
  STL em float já tira faces planas do plano. Um teste exato de
  coplanaridade seria estrito demais aqui.
- Um vértice em cima do plano: o Orca **trunca** o XY (`coord_t(float)`),
  mas arredonda os pontos de aresta. O exato arredonda os dois do mesmo jeito.
- Arc fitting (`Circle::try_create_circle`): estudei, mas deixei para
  depois. Com o objeto centrado, as coordenadas ficam abaixo de 2^28 nm, e o
  erro do centro em `double` fica bem abaixo de 1 nm. O ganho mensurável
  hoje está no corte, não no arco.

## Como aplicar e rodar

O patch é para o OrcaSlicer no commit `d2f99d04` (30/11/2026). O SNAM usa o
GMP e o MPFR, que o Orca já compila para o CGAL.

```sh
git clone https://github.com/OrcaSlicer/OrcaSlicer.git && cd OrcaSlicer
git checkout d2f99d04c29a467e8626d9fbbb0d0cc1b42f8f53
git apply ~/samasama/integrations/orca/orcaslicer-snam.patch
# build normal do Orca (build_linux.sh / deps), acrescentando ao cmake:
#   -DSNAM_DIR=$HOME/samasama
SNAM_EXACT_SLICE=1 ./build/package/bin/orca-slicer   # fatiamento exato
```

Sem `-DSNAM_DIR` o patch não muda nada. Sem `SNAM_EXACT_SLICE=1` o Orca
fatia em float, como antes. Se o SNAM falhar (falta de memória, por
exemplo), o Orca registra o erro no log e volta para o float.

Benchmark e testes, sem o Orca (precisa de Eigen 3 para o benchmark):

```sh
sudo apt install libgmp-dev libmpfr-dev libeigen3-dev
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build
ctest --test-dir build -R slice
./build/integrations/orca/test_slice 200        # diferencial longo
./build/integrations/orca/bench_slice OrcaSlicer/tests/data/*.obj
./integrations/orca/check_orca.sh OrcaSlicer build OrcaSlicer/tests/data/extruder_idler.obj
```

## Arquivos

- `snam_slice.h`, `snam_slice.c`: o corte exato, em C11, com API C.
- `orca_ref.cpp`: o caminho em float do Orca, copiado do
  `TriangleMeshSlicer.cpp` (AGPL-3.0), para comparar.
- `bench_slice.cpp`: o benchmark; `resultados.md`: a saída completa.
- `test_slice.c`: casos à mão e o diferencial filtro × exato.
- `orcaslicer-snam.patch`: o patch no Orca (CMake + `TriangleMeshSlicer.cpp`).
- `orca_slice_check.cpp`, `check_orca.sh`: a conferência dentro do Orca.
