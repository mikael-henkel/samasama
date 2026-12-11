#!/usr/bin/env bash
# Roteiro padrão de comparativos do SNAM: um comando, sempre o mesmo teste.
#
#   bench/comparativo.sh
#
# Compila a versão atual (Release) e roda, nesta ordem:
#   1. as suítes de teste (só para saber que o que se mede está certo);
#   2. SNAM contra o computador comum: float, double, long double, __float128;
#   3. SNAM contra MPFR (precisão arbitrária de ponto flutuante);
#   4. SNAM contra FLINT (nf, qqbar, ca: aritmética exata) e o custo por conta;
#   5. SNAM atual contra a versão anterior: tempos, cancelamento extremo e
#      100 mil expressões comparadas linha a linha.
# Tudo vai para bench/resultados/AAAA-MM-DD_HHMM.txt (e ultimo.txt).
#
# Variáveis opcionais:
#   MPFR_PREFIX   onde está o MPFR   (padrão: ../.mpfr-local, se existir)
#   FLINT_PREFIX  onde está o FLINT  (padrão: ../.flint-local, se existir)
#   SNAM_ANTIGO   fonte da versão anterior (padrão: ../samasama; "" pula)
#   BUILD         pasta dos builds   (padrão: build-comparativo)
#   CPU           núcleo fixo para medir com taskset (padrão: 2; "" não fixa)
#   CRUZADO       expressões na comparação com a versão anterior (padrão 100000)
set -u
SRC=$(cd "$(dirname "$0")/.." && pwd)
UP=$(cd "$SRC/.." && pwd)
MPFR_PREFIX=${MPFR_PREFIX-$([ -d "$UP/.mpfr-local" ] && echo "$UP/.mpfr-local")}
FLINT_PREFIX=${FLINT_PREFIX-$([ -d "$UP/.flint-local" ] && echo "$UP/.flint-local")}
SNAM_ANTIGO=${SNAM_ANTIGO-$([ -d "$UP/samasama" ] && echo "$UP/samasama")}
BUILD=${BUILD:-$SRC/build-comparativo}
CPU=${CPU-2}
CRUZADO=${CRUZADO:-100000}
OUT_DIR=$SRC/bench/resultados
STAMP=$(date +%Y-%m-%d_%H%M)
OUT=$OUT_DIR/$STAMP.txt
mkdir -p "$OUT_DIR" "$BUILD"
LOG=$BUILD/compilacao.log
: > "$LOG"

PIN=()
if [ -n "$CPU" ] && command -v taskset >/dev/null; then PIN=(taskset -c "$CPU"); fi

cmake_args=(-DCMAKE_BUILD_TYPE=Release -DSNAM_BENCH=ON)
MPFR_LIB=()      # a versão anterior arredonda com MPFR: as ferramentas precisam dele
if [ -n "$MPFR_PREFIX" ]; then
  lib=$(ls "$MPFR_PREFIX"/lib/libmpfr.a "$MPFR_PREFIX"/lib/libmpfr.so 2>/dev/null | head -1)
  cmake_args+=(-DMPFR_INCLUDE_DIR="$MPFR_PREFIX/include" -DMPFR_LIBRARY="$lib")
  MPFR_LIB=("$lib")
elif ldconfig -p 2>/dev/null | grep -q libmpfr; then
  MPFR_LIB=(-lmpfr)
fi

compila() {  # compila <fonte> <pasta> [args extras]
  local fonte=$1 pasta=$2; shift 2
  cmake -S "$fonte" -B "$pasta" "${cmake_args[@]}" "$@" >> "$LOG" 2>&1 &&
    cmake --build "$pasta" -j"$(nproc)" >> "$LOG" 2>&1
}

secao() { printf '\n==================== %s ====================\n\n' "$1"; }

{
  echo "SNAM: roteiro padrão de comparativos"
  echo "data:        $(date '+%Y-%m-%d %H:%M')"
  if git -C "$SRC" rev-parse --git-dir >/dev/null 2>&1; then
    sujo=$([ -n "$(git -C "$SRC" status --porcelain)" ] && echo " + alterações não salvas no git")
    echo "versão:      $(git -C "$SRC" rev-parse --abbrev-ref HEAD) $(git -C "$SRC" rev-parse --short HEAD)$sujo"
  fi
  echo "processador: $(grep -m1 'model name' /proc/cpuinfo 2>/dev/null | cut -d: -f2 | sed 's/^ //')"
  echo "compilador:  $(cc --version | head -1)"
  echo "medido em:   ${PIN[*]:-qualquer núcleo}"
  echo "MPFR:        ${MPFR_PREFIX:-não encontrado}"
  echo "FLINT:       ${FLINT_PREFIX:-não encontrado}"
  echo "anterior:    ${SNAM_ANTIGO:-pulada}"

  secao "compilação e testes"
  flint_args=()
  [ -n "$FLINT_PREFIX" ] && flint_args=(-DCMAKE_PREFIX_PATH="$FLINT_PREFIX")
  if ! compila "$SRC" "$BUILD/atual" "${flint_args[@]}"; then
    echo "a versão atual não compilou; veja $LOG"; exit 1
  fi
  ctest --test-dir "$BUILD/atual" 2>&1 | grep -E "tests passed|Failed|\*\*\*"
  B=$BUILD/atual

  secao "1. contra o computador comum (float, double, long double, __float128)"
  "${PIN[@]}" "$B/bench_padrao"

  secao "2. contra MPFR (ponto flutuante com precisão escolhida)"
  if [ -x "$B/bench_mpfr" ]; then "${PIN[@]}" "$B/bench_mpfr"; else echo "pulado: MPFR não encontrado"; fi

  secao "3. contra FLINT (aritmética exata)"
  if [ -x "$B/bench_flint" ]; then "${PIN[@]}" "$B/bench_flint"; else echo "pulado: FLINT não encontrado (defina FLINT_PREFIX)"; fi

  secao "4. código gerado (bench_alg)"
  "${PIN[@]}" "$B/bench_alg"

  secao "5. contra a versão anterior"
  if [ -z "$SNAM_ANTIGO" ]; then
    echo "pulado: SNAM_ANTIGO vazio"
  elif ! compila "$SNAM_ANTIGO" "$BUILD/anterior"; then
    echo "a versão anterior não compilou; veja $LOG"
  else
    A=$BUILD/anterior
    echo "tempo por operação (bench_num, ns):"
    printf '  %-16s %12s %12s %8s\n' "carga" "anterior" "atual" "ganho"
    "${PIN[@]}" "$A/bench_num" --json > "$BUILD/num_anterior.json"
    "${PIN[@]}" "$B/bench_num" --json > "$BUILD/num_atual.json"
    join -t'|' \
      <(sed -E 's/.*"carga":"([^"]*)","ns_por_op":([0-9.]+).*/\1|\2/' "$BUILD/num_anterior.json" | sort) \
      <(sed -E 's/.*"carga":"([^"]*)","ns_por_op":([0-9.]+).*/\1|\2/' "$BUILD/num_atual.json" | sort) |
      awk -F'|' '{ printf "  %-16s %12.1f %12.1f %7.1fx\n", $1, $2, $3, $2 / $3 }'
    echo
    echo "cancelamento extremo, (√2−1)^k·2^m em double:"
    ok=1
    for v in anterior atual; do
      pasta=$A; fonte=$SNAM_ANTIGO
      [ $v = atual ] && { pasta=$B; fonte=$SRC; }
      cc -std=c11 -O2 -I "$fonte/include" "$SRC/tools/cancelamento.c" "$pasta/libsnam.a" "${MPFR_LIB[@]}" -lgmp -lm \
        -o "$BUILD/cancelamento_$v" >> "$LOG" 2>&1 || ok=0
    done
    if [ $ok = 1 ]; then
      # cada linha: "k= <k>  <status...>  <valor>  <tempo> ms"
      resume() { awk '{ st = ""; for (i = 3; i <= NF - 3; i++) st = st (st ? " " : "") $i
                        v = st == "ok" ? $(NF - 2) : "FALHOU (" st ")"
                        printf "%s|%s|%s ms\n", $2, v, $(NF - 1) }'; }
      paste -d'|' <("${PIN[@]}" "$BUILD/cancelamento_anterior" | resume) \
                  <("${PIN[@]}" "$BUILD/cancelamento_atual" | resume) |
        awk -F'|' 'BEGIN { printf "  %6s  %-38s %9s   %-22s %9s\n", "k", "anterior", "", "atual", "" }
                   { printf "  %6s  %-38s %9s   %-22s %9s\n", $1, $2, $3, ($5 == $2 ? "igual" : $5), $6 }'
    fi
    echo
    echo "mesmas $CRUZADO expressões nas duas versões (valor exato, double, float, status):"
    ok=1
    for v in anterior atual; do
      pasta=$A; fonte=$SNAM_ANTIGO
      [ $v = atual ] && { pasta=$B; fonte=$SRC; }
      cc -std=c11 -O2 -I "$fonte/include" "$SRC/tools/cruzado.c" "$pasta/libsnam.a" "${MPFR_LIB[@]}" -lgmp -lm \
        -o "$BUILD/cruzado_$v" >> "$LOG" 2>&1 || ok=0
    done
    if [ $ok = 1 ]; then
      "$BUILD/cruzado_anterior" "$CRUZADO" 7 > "$BUILD/cruzado_anterior.txt" &
      "$BUILD/cruzado_atual" "$CRUZADO" 7 > "$BUILD/cruzado_atual.txt" &
      wait
      dif=$(diff "$BUILD/cruzado_anterior.txt" "$BUILD/cruzado_atual.txt" | grep -c '^>')
      echo "  $(wc -l < "$BUILD/cruzado_atual.txt") linhas, $dif diferentes"
    else
      echo "  não compilou; veja $LOG"
    fi
  fi
} 2>&1 | tee "$OUT"

cp "$OUT" "$OUT_DIR/ultimo.txt"
anteriores=$(ls "$OUT_DIR"/20*.txt 2>/dev/null | grep -v "$STAMP" | tail -1)
echo
echo "salvo em $OUT"
if [ -n "$anteriores" ]; then echo "para comparar com a rodada anterior: diff $anteriores $OUT"; fi
exit 0
