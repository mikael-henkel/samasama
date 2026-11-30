# SNAM no Ship of Harkinian

O Ship of Harkinian (port de código aberto do Ocarina of Time) desenha com o
Fast3D da libultraship. No GBI original do N64, as matrizes chegam em ponto
fixo s15.16 e os vértices em int16, ou seja, são números racionais exatos.
O Fast3D converte tudo para float, multiplica as matrizes em float e
transforma cada vértice com 4 produtos em float por coordenada.

Este patch mantém, ao lado das matrizes float, as mesmas matrizes em inteiros
exatos (`snam_mtx.h`). Os produtos de matrizes e a transformação de cada
vértice são feitos sem perda, e cada coordenada de recorte (x, y, z, w) só
arredonda uma vez, no fim, para o float mais próximo.

## O que o benchmark mostra (`bench_vertex.c`, sem o jogo)

Matrizes no estilo do Ocarina: perspectiva de 60°, near 10, far 12800,
câmera em qualquer ponto do mapa e objetos com escala de ator.

| | resultado |
|---|---|
| vértices com bits diferentes entre float e exato | 99,8% |
| erro do float na tela 4K | máximo 0,08 px, médio 0,0002 px |
| erro do float na profundidade | até ~240 passos de um z-buffer de 24 bits |
| tempo por vértice | float ~1,5 ns, exato ~8–10 ns |

O erro na tela fica abaixo de um pixel. O ganho que pode aparecer é na
profundidade: menos tremido (z-fighting) entre superfícies muito próximas.
O custo é de alguns nanossegundos por vértice na CPU, ou seja, uma fração de
milissegundo por frame.

```sh
gcc -O2 -std=c11 -ffp-contract=off bench_vertex.c -lm -o bench_vertex && ./bench_vertex
```

## Como aplicar e rodar

O patch é para a libultraship no commit `da6daf1a` (submódulo do Shipwright
em novembro de 2026). Precisa de GCC ou Clang, por causa do `__int128`. No
MSVC o patch compila, mas fica desligado.

```sh
git clone https://github.com/HarbourMasters/Shipwright.git && cd Shipwright
git submodule update --init
sudo apt install gcc g++ $(cat linux-build-deps/apt.txt)
cd libultraship
git checkout da6daf1a50a5e46d6641408d52227e31e85e46df
git apply ~/Documents/Codex/samasama/integrations/soh/libultraship-snam.patch
cd ..
cmake -S . -B build-cmake -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build-cmake --target GenerateSohOtr
cmake --build build-cmake
```

Na primeira execução o jogo pede a tua ROM do Ocarina para extrair os dados.

```sh
cd build-cmake/soh
./soh.elf                                  # original (float)
SNAM_EXACT=1 ./soh.elf                     # vértices exatos
SNAM_EXACT_STATS=1 ./soh.elf               # desenha em float e compara os dois
SNAM_EXACT=1 SNAM_EXACT_STATS=1 ./soh.elf  # desenha exato e compara
```

Com `SNAM_EXACT_STATS=1`, a cada 600 frames sai uma linha `[snam]` no
terminal. Ela traz quantos vértices passaram pelo caminho exato, quantos
ficaram diferentes do float e o maior desvio de profundidade.

Para comparar, use o contador de FPS do próprio jogo (menu de melhorias) e
lugares com decalques e superfícies coladas: sombras no chão, grama, as
paredes do Templo do Tempo e cenas longas como o Campo de Hyrule.

## O que não muda

- A matemática do jogo (física, colisão, câmera) continua em float. O patch
  só mexe na transformação de vértices do renderizador.
- A iluminação e os testes de recorte continuam em float.
- Com `GBI_FLOATS` (matrizes já em float) o caminho exato fica desligado.
