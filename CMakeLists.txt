cmake_minimum_required(VERSION 3.20)
project(snam VERSION 0.1.0 LANGUAGES C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "" FORCE)
endif()

option(SNAM_SANITIZE "ASan + UBSan" OFF)
option(SNAM_WERROR "Warnings viram erro" OFF)
option(SNAM_BENCH "Compila os benchmarks" ON)

list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)
find_package(GMP REQUIRED)
# MPFR só serve de referência independente nos testes e no fuzzing:
# a biblioteca calcula tudo com inteiros (GMP).
find_package(MPFR)

# Regras de ponto flutuante valem para tudo, inclusive o código gerado:
# sem contração implícita (o GCC usa -ffp-contract=fast por padrão) e sem
# -ffast-math. FMA só quando o IR pede, via fma().
add_library(snam_flags INTERFACE)
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(snam_flags INTERFACE
    -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wno-sign-conversion
    -ffp-contract=off -fno-fast-math)
  if(SNAM_WERROR)
    target_compile_options(snam_flags INTERFACE -Werror)
  endif()
  if(SNAM_SANITIZE)
    target_compile_options(snam_flags INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(snam_flags INTERFACE -fsanitize=address,undefined)
  endif()
elseif(MSVC)
  target_compile_options(snam_flags INTERFACE /W4 /fp:precise /utf-8)
endif()

find_library(M_LIB m)

add_library(snam
  src/num.c
  src/inv.c
  src/quad.c
  src/sym.c
  src/round.c
  src/ir.c
  src/emit_c.c
  src/emit_ratio.c
  src/emit_alg.c
  src/geo.c)
target_include_directories(snam PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(snam PUBLIC GMP::GMP PRIVATE snam_flags)
if(M_LIB)
  target_link_libraries(snam PUBLIC ${M_LIB})
endif()

# Gerador do teste dos conjugados: roda no build e produz C.
add_executable(snam_gen_conj tools/gen_conj.c)
target_link_libraries(snam_gen_conj PRIVATE snam snam_flags)
set(SNAM_GEN_DIR ${CMAKE_CURRENT_BINARY_DIR}/gen)
add_custom_command(
  OUTPUT ${SNAM_GEN_DIR}/conj_gen.c ${SNAM_GEN_DIR}/conj_ratio_gen.c
  COMMAND ${CMAKE_COMMAND} -E make_directory ${SNAM_GEN_DIR}
  COMMAND snam_gen_conj strict ${SNAM_GEN_DIR}/conj_gen.c
  COMMAND snam_gen_conj ratio ${SNAM_GEN_DIR}/conj_ratio_gen.c
  DEPENDS snam_gen_conj
  COMMENT "SNAM: gerando conj_gen.c e conj_ratio_gen.c")

enable_testing()
# round e rt conferem contra o MPFR: só existem quando ele foi encontrado
set(SNAM_TESTS num coef ir geo)
if(MPFR_FOUND)
  list(APPEND SNAM_TESTS round rt)
endif()
foreach(t ${SNAM_TESTS})
  add_executable(test_${t} tests/test_${t}.c)
  target_link_libraries(test_${t} PRIVATE snam snam_flags)
  if(MPFR_FOUND)
    target_link_libraries(test_${t} PRIVATE MPFR::MPFR)
  endif()
  add_test(NAME ${t} COMMAND test_${t})
endforeach()

# capacidades novas, conferidas contra o MPFR
if(MPFR_FOUND)
  add_executable(test_eq tests/test_eq.c)
  target_link_libraries(test_eq PRIVATE snam snam_flags MPFR::MPFR)
  add_test(NAME eq COMMAND test_eq)
endif()

# Modo algébrico: exemplos gerados em tempo de build; as variantes _x forçam o
# caminho exato do runtime para testá-lo em todas as entradas.
add_executable(snam_gen_alg tools/gen_alg.c)
target_link_libraries(snam_gen_alg PRIVATE snam snam_flags)
target_include_directories(snam_gen_alg PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tools)
set(SNAM_ALG_GEN ${SNAM_GEN_DIR}/alg_rot_gen.c ${SNAM_GEN_DIR}/alg_rot_x_gen.c ${SNAM_GEN_DIR}/alg_rot_strict_gen.c
                 ${SNAM_GEN_DIR}/alg_wide_gen.c ${SNAM_GEN_DIR}/alg_wide_x_gen.c)
add_custom_command(
  OUTPUT ${SNAM_ALG_GEN}
  COMMAND ${CMAKE_COMMAND} -E make_directory ${SNAM_GEN_DIR}
  COMMAND snam_gen_alg rot alg ${SNAM_GEN_DIR}/alg_rot_gen.c snam_alg_rot
  COMMAND snam_gen_alg rot alg ${SNAM_GEN_DIR}/alg_rot_x_gen.c snam_alg_rot_x
  COMMAND snam_gen_alg rot strict ${SNAM_GEN_DIR}/alg_rot_strict_gen.c snam_alg_rot_strict
  COMMAND snam_gen_alg wide alg ${SNAM_GEN_DIR}/alg_wide_gen.c snam_alg_wide
  COMMAND snam_gen_alg wide alg ${SNAM_GEN_DIR}/alg_wide_x_gen.c snam_alg_wide_x
  DEPENDS snam_gen_alg
  COMMENT "SNAM: gerando os exemplos do modo algébrico")
set_source_files_properties(${SNAM_GEN_DIR}/alg_rot_x_gen.c ${SNAM_GEN_DIR}/alg_wide_x_gen.c
  PROPERTIES COMPILE_DEFINITIONS SNAM_RT_ALG_EXACT_ONLY)
add_executable(test_alg tests/test_alg.c ${SNAM_ALG_GEN})
target_link_libraries(test_alg PRIVATE snam snam_flags)
target_include_directories(test_alg PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tools)
add_test(NAME alg COMMAND test_alg)
add_test(NAME golden_alg COMMAND ${CMAKE_COMMAND} -E compare_files
  ${SNAM_GEN_DIR}/alg_rot_gen.c ${CMAKE_CURRENT_SOURCE_DIR}/tests/golden/alg_rot_gen.c)

add_executable(test_fp_contract tests/test_fp_contract.c tests/fp_probe.c)
target_link_libraries(test_fp_contract PRIVATE snam snam_flags)
add_test(NAME fp_contract COMMAND test_fp_contract)

add_executable(test_conj_ab tests/test_conj_ab.c ${SNAM_GEN_DIR}/conj_gen.c ${SNAM_GEN_DIR}/conj_ratio_gen.c)
target_link_libraries(test_conj_ab PRIVATE snam snam_flags)
add_test(NAME conj_ab COMMAND test_conj_ab)

# Determinismo: o código gerado precisa bater byte a byte com a referência.
add_test(NAME golden_conj COMMAND ${CMAKE_COMMAND} -E compare_files
  ${SNAM_GEN_DIR}/conj_ratio_gen.c ${CMAKE_CURRENT_SOURCE_DIR}/tests/golden/conj_ratio_gen.c)
add_test(NAME golden_conj_strict COMMAND ${CMAKE_COMMAND} -E compare_files
  ${SNAM_GEN_DIR}/conj_gen.c ${CMAKE_CURRENT_SOURCE_DIR}/tests/golden/conj_gen.c)

if(SNAM_BENCH)
  add_executable(bench_num bench/bench_num.c)
  target_link_libraries(bench_num PRIVATE snam snam_flags)
  add_executable(bench_conj bench/bench_conj.c ${SNAM_GEN_DIR}/conj_gen.c ${SNAM_GEN_DIR}/conj_ratio_gen.c)
  target_link_libraries(bench_conj PRIVATE snam snam_flags)
  add_executable(bench_rt bench/bench_rt.c)
  target_link_libraries(bench_rt PRIVATE snam_flags)
  target_include_directories(bench_rt PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
  add_executable(bench_alg bench/bench_alg.c ${SNAM_GEN_DIR}/alg_rot_gen.c ${SNAM_GEN_DIR}/alg_rot_strict_gen.c)
  target_link_libraries(bench_alg PRIVATE snam snam_flags m)
  target_include_directories(bench_alg PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tools)
  # SNAM contra float, double, long double e (se houver) __float128
  include(CheckCSourceCompiles)
  set(CMAKE_REQUIRED_LIBRARIES quadmath)
  check_c_source_compiles("#include <quadmath.h>
int main(void) { __float128 x = 2; return (int)sqrtq(x); }" SNAM_HAVE_QUADMATH)
  unset(CMAKE_REQUIRED_LIBRARIES)
  add_executable(bench_padrao bench/bench_padrao.c ${SNAM_GEN_DIR}/alg_rot_gen.c)
  target_link_libraries(bench_padrao PRIVATE snam snam_flags m)
  target_include_directories(bench_padrao PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tools)
  if(SNAM_HAVE_QUADMATH)
    target_compile_definitions(bench_padrao PRIVATE SNAM_HAVE_QUADMATH)
    target_link_libraries(bench_padrao PRIVATE quadmath)
  endif()
  # SNAM contra o MPFR em várias precisões (e conferência das respostas)
  if(MPFR_FOUND)
    add_executable(bench_mpfr bench/bench_mpfr.c ${SNAM_GEN_DIR}/alg_rot_gen.c)
    target_link_libraries(bench_mpfr PRIVATE snam snam_flags MPFR::MPFR m)
    target_include_directories(bench_mpfr PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tools)
  endif()
  # SNAM contra o FLINT (opcional: -DCMAKE_PREFIX_PATH=<instalação do FLINT>)
  find_path(FLINT_INCLUDE_DIR flint/qqbar.h)
  find_library(FLINT_LIBRARY flint)
  if(MPFR_FOUND AND FLINT_INCLUDE_DIR AND FLINT_LIBRARY)
    find_package(Threads REQUIRED)
    add_executable(bench_flint bench/bench_flint.c ${SNAM_GEN_DIR}/alg_rot_gen.c)
    target_include_directories(bench_flint SYSTEM PRIVATE ${FLINT_INCLUDE_DIR})
    target_include_directories(bench_flint PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tools)
    target_link_libraries(bench_flint PRIVATE snam snam_flags ${FLINT_LIBRARY} MPFR::MPFR Threads::Threads m)
  endif()
  add_executable(bench_mesh bench/bench_mesh.c)
  target_link_libraries(bench_mesh PRIVATE snam snam_flags)
endif()

# Fuzzing diferencial: o ctest roda uma passada curta e determinística.
# Rodada longa: ./fuzz_diff 0 <semente> <segundos>
if(MPFR_FOUND)
  add_executable(fuzz_diff fuzz/fuzz_diff.c)
  target_link_libraries(fuzz_diff PRIVATE snam snam_flags MPFR::MPFR)
  add_test(NAME fuzz_diff COMMAND fuzz_diff 2000 1)
  add_test(NAME fuzz_eq COMMAND fuzz_diff 2000 1 0 eq)
endif()
add_executable(fuzz_emit fuzz/fuzz_emit.c)
target_link_libraries(fuzz_emit PRIVATE snam snam_flags)
if(UNIX)
  add_test(NAME fuzz_emit COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/fuzz/fuzz_emit.sh ${CMAKE_CURRENT_BINARY_DIR} 40 1)
endif()
