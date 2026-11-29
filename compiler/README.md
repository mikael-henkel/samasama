# Compilador `.snam` (fase 3)

Ainda vazio de propósito: a sintaxe vem depois que núcleo e IR estiverem
estáveis. Plano:

1. Lexer e parser descendente recursivo à mão (sem gerador), em C.
2. Árvore → verificação de tipos (exact vs. execução) → IR (`snam/ir.h`).
3. `snamc arquivo.snam -o saida.c` usando `snam_ir_emit_c`.
4. `snamc --eval` usando `snam_ir_eval` (referência exata).
5. Depois: backend SPIR-V a partir do mesmo IR.
