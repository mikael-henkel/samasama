#!/usr/bin/env bash
# Fuzzing do emissor: fuzz/fuzz_emit.sh <dir-do-build> [sementes] [primeira]
# Para cada semente: gera, compila (caminho normal e exato forçado) e compara.
set -u
B=${1:?dir do build}; N=${2:-200}; S0=${3:-1}
SRC=$(cd "$(dirname "$0")/.." && pwd)
T=$(mktemp -d)
CC=${CC:-cc}
ok=0; skip=0; fail=0
for ((s = S0; s < S0 + N; s++)); do
  "$B/fuzz_emit" "$s" "$T/p.c" "$T/d.txt"; r=$?
  if [ $r -eq 3 ]; then skip=$((skip + 1)); continue; fi
  if [ $r -ne 0 ]; then echo "semente $s: gerador falhou"; fail=$((fail + 1)); continue; fi
  for x in "" "-DSNAM_RT_ALG_EXACT_ONLY"; do
    if ! $CC -std=c11 -O2 $x -I "$SRC/include" "$T/p.c" "$SRC/fuzz/fuzz_emit_main.c" -o "$T/p" 2> "$T/cc.txt"; then
      echo "semente $s: não compilou ($x)"; head -5 "$T/cc.txt"; fail=$((fail + 1)); continue 2
    fi
    if ! "$T/p" "$T/d.txt"; then echo "semente $s: divergiu ($x)"; cp "$T/p.c" "$T/falha_$s.c"; fail=$((fail + 1)); continue 2; fi
  done
  ok=$((ok + 1))
done
echo "fuzz_emit: $ok programas conferidos, $skip recusados pelo emissor, $fail falhas"
[ $fail -eq 0 ]
