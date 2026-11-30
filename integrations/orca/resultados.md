# bench_slice: saída completa

Gerada com `./build/integrations/orca/bench_slice` (GCC 13, `-O3`, VM x86-64
com 4 núcleos, uma thread) sobre os modelos de teste do OrcaSlicer no commit
`d2f99d04`. Colunas explicadas no README.

| modelo | posição | faces | segmentos | topologia ≠ (só Orca+só exato+outra) | pontas ≠ | desvio máx (nm) | float sem×com FMA ≠ | comprimento zero Orca / exato | Orca ms | exato ms | caminho exato |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| escada (CAD em z=−5) | centrado | 480 | 6720 | 32+32+32 | 65.1% | 2 | 0 | 4 / 36 | 0.35 | 1.20 | 1.9187% |
| escada (CAD em z=−5) | girado 30° Z | 480 | 6720 | 32+32+32 | 84.7% | 5 | 3092 | 4 / 31 | 0.17 | 1.04 | 1.9187% |
| escada (CAD em z=−5) | escala 1,13 | 480 | 7600 | 0+0+0 | 67.4% | 4 | 0 | 0 / 0 | 0.18 | 0.78 | 0.8180% |
| escada (CAD em z=−5) | inclinado 17° X | 480 | 11119 | 0+0+0 | 68.7% | 12 | 1000 | 0 / 0 | 0.72 | 1.66 | 0.4896% |
| cilindro 256 lados | centrado | 1024 | 25600 | 0+0+0 | 27.1% | 1 | 0 | 0 / 0 | 1.59 | 3.66 | 0.4068% |
| cilindro 256 lados | girado 30° Z | 1024 | 25600 | 0+0+0 | 38.4% | 1 | 8334 | 0 / 0 | 0.89 | 2.34 | 0.3945% |
| cilindro 256 lados | escala 1,13 | 1024 | 28672 | 0+0+0 | 23.6% | 1 | 0 | 0 / 0 | 0.76 | 2.56 | 0.3527% |
| cilindro 256 lados | inclinado 17° X | 1024 | 28054 | 0+0+0 | 33.0% | 14 | 2768 | 0 / 0 | 0.77 | 1.82 | 0.0035% |
| 20mm_cube.obj | centrado | 12 | 800 | 0+0+0 | 0.0% | 0 | 0 | 0 / 0 | 0.02 | 0.05 | 0.0993% |
| 20mm_cube.obj | girado 30° Z | 12 | 800 | 0+0+0 | 1.5% | 1 | 0 | 0 / 0 | 0.02 | 0.05 | 0.0993% |
| 20mm_cube.obj | escala 1,13 | 12 | 904 | 0+0+0 | 8.8% | 1 | 0 | 0 / 0 | 0.02 | 0.06 | 0.0880% |
| 20mm_cube.obj | inclinado 17° X | 12 | 942 | 0+0+0 | 58.1% | 2 | 542 | 0 / 0 | 0.02 | 0.06 | 0.1263% |
| pyramid.obj | centrado | 6 | 800 | 0+0+0 | 0.0% | 0 | 0 | 0 / 0 | 0.02 | 0.05 | 0.1246% |
| pyramid.obj | girado 30° Z | 6 | 800 | 0+0+0 | 3.5% | 1 | 0 | 0 / 0 | 0.02 | 0.05 | 0.1246% |
| pyramid.obj | escala 1,13 | 6 | 904 | 0+0+0 | 6.2% | 1 | 0 | 0 / 0 | 0.02 | 0.06 | 0.1103% |
| pyramid.obj | inclinado 17° X | 6 | 853 | 0+0+0 | 31.2% | 2 | 0 | 0 / 0 | 0.02 | 0.05 | 0.0700% |
| sloping_hole.obj | centrado | 136 | 3400 | 0+0+0 | 10.6% | 1 | 0 | 0 / 0 | 0.08 | 0.31 | 0.3595% |
| sloping_hole.obj | girado 30° Z | 136 | 3400 | 0+0+0 | 38.8% | 1 | 1442 | 0 / 0 | 0.08 | 0.27 | 0.3595% |
| sloping_hole.obj | escala 1,13 | 136 | 3808 | 0+0+0 | 26.3% | 1 | 0 | 0 / 0 | 0.09 | 0.36 | 0.3214% |
| sloping_hole.obj | inclinado 17° X | 136 | 4907 | 0+0+0 | 60.1% | 9 | 2014 | 0 / 0 | 0.12 | 0.35 | 0.0600% |
| overhang.obj | centrado | 118 | 949 | 0+0+0 | 100.0% | 124 | 0 | 0 / 0 | 0.02 | 0.11 | 1.0311% |
| overhang.obj | girado 30° Z | 118 | 949 | 0+0+0 | 100.0% | 149 | 166 | 0 / 0 | 0.02 | 0.11 | 1.0311% |
| overhang.obj | escala 1,13 | 118 | 1105 | 0+0+0 | 100.0% | 63 | 0 | 0 / 0 | 0.03 | 0.18 | 0.8907% |
| overhang.obj | inclinado 17° X | 118 | 3644 | 0+0+0 | 100.0% | 205 | 1848 | 0 / 0 | 0.09 | 0.53 | 0.4497% |
| bridge.obj | centrado | 28 | 580 | 0+0+0 | 0.0% | 0 | 0 | 0 / 0 | 0.01 | 0.06 | 0.5722% |
| bridge.obj | girado 30° Z | 28 | 580 | 0+0+0 | 97.9% | 9 | 236 | 0 / 0 | 0.01 | 0.06 | 0.5722% |
| bridge.obj | escala 1,13 | 28 | 652 | 0+0+0 | 4.3% | 2 | 0 | 0 / 0 | 0.02 | 0.06 | 0.5104% |
| bridge.obj | inclinado 17° X | 28 | 732 | 0+0+0 | 98.1% | 15 | 0 | 0 / 0 | 0.02 | 0.08 | 0.5313% |
| ipadstand.obj | centrado | 56 | 2365 | 0+0+0 | 89.9% | 5 | 0 | 11 / 10 | 0.06 | 0.17 | 0.2994% |
| ipadstand.obj | girado 30° Z | 56 | 2365 | 0+0+0 | 100.0% | 8 | 1448 | 10 / 16 | 0.06 | 0.17 | 0.2994% |
| ipadstand.obj | escala 1,13 | 56 | 2664 | 3+13+4 | 92.2% | 30 | 0 | 10 / 16 | 0.06 | 0.18 | 0.1034% |
| ipadstand.obj | inclinado 17° X | 56 | 2584 | 0+0+0 | 94.5% | 48 | 972 | 11 / 10 | 0.06 | 0.18 | 0.0839% |
| extruder_idler.obj | centrado | 3586 | 26720 | 0+0+0 | 88.9% | 4 | 0 | 2 / 4 | 1.00 | 2.19 | 0.0000% |
| extruder_idler.obj | girado 30° Z | 3586 | 26720 | 0+0+0 | 99.8% | 9 | 28446 | 2 / 2 | 1.01 | 2.20 | 0.0000% |
| extruder_idler.obj | escala 1,13 | 3586 | 30255 | 0+0+0 | 94.5% | 78 | 2 | 0 / 1 | 1.09 | 2.44 | 0.0000% |
| extruder_idler.obj | inclinado 17° X | 3586 | 28230 | 0+0+0 | 94.4% | 427 | 21180 | 2 / 2 | 1.10 | 2.36 | 0.0000% |
| frog_legs.obj | centrado | 18334 | 14910 | 0+0+0 | 98.2% | 6 | 0 | 0 / 0 | 0.94 | 6.08 | 1.7971% |
| frog_legs.obj | girado 30° Z | 18334 | 14910 | 0+0+0 | 99.8% | 9 | 11632 | 0 / 0 | 0.97 | 6.72 | 1.7971% |
| frog_legs.obj | escala 1,13 | 18334 | 17593 | 0+0+0 | 92.7% | 6 | 0 | 0 / 0 | 1.27 | 8.12 | 1.7102% |
| frog_legs.obj | inclinado 17° X | 18334 | 25982 | 0+0+0 | 95.3% | 229 | 1470 | 0 / 0 | 1.81 | 3.29 | 0.0000% |
| belt_temp_tower_230_190.stl | centrado | 5720 | 107534 | 0+0+0 | 98.4% | 41 | 0 | 0 / 0 | 3.70 | 9.00 | 0.1506% |
| belt_temp_tower_230_190.stl | girado 30° Z | 5720 | 107534 | 0+0+0 | 100.0% | 67 | 90876 | 0 / 0 | 3.54 | 9.03 | 0.1499% |
| belt_temp_tower_230_190.stl | escala 1,13 | 5720 | 121479 | 0+0+0 | 98.7% | 695 | 0 | 0 / 0 | 4.01 | 11.42 | 0.1400% |
| belt_temp_tower_230_190.stl | inclinado 17° X | 5720 | 123550 | 0+0+0 | 98.1% | 17126 | 42116 | 0 / 0 | 4.20 | 12.56 | 0.1369% |
| Prusa.stl | centrado | 614 | 2168 | 0+0+0 | 87.1% | 3 | 0 | 0 / 0 | 0.08 | 0.58 | 2.6138% |
| Prusa.stl | girado 30° Z | 614 | 2168 | 0+0+0 | 91.7% | 4 | 2112 | 0 / 0 | 0.08 | 0.53 | 2.6138% |
| Prusa.stl | escala 1,13 | 614 | 2760 | 0+0+0 | 86.9% | 3 | 0 | 0 / 0 | 0.07 | 0.94 | 2.0957% |
| Prusa.stl | inclinado 17° X | 614 | 4646 | 0+0+0 | 92.0% | 98 | 0 | 0 / 0 | 0.14 | 0.75 | 0.3908% |

`hash exato 96eaae110bad526c, hash Orca (este build, sem FMA) d7959cd118d75cc5`
