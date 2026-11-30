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
find_package(MPFR REQUIRED)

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
  src/round.c
  src/ir.c
  src/emit_c.c
  src/emit_ratio.c
  src/emit_spirv.c
  src/geo.c)
target_include_directories(snam PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(snam PUBLIC MPFR::MPFR GMP::GMP PRIVATE snam_flags)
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
foreach(t num coef round rt ir geo)
  add_executable(test_${t} tests/test_${t}.c)
  target_link_libraries(test_${t} PRIVATE snam snam_flags)
  add_test(NAME ${t} COMMAND test_${t})
endforeach()

# SPIR-V: estrutura e erros sempre; spirv-val e execução no Vulkan quando
# as ferramentas existem (Vulkan sem dispositivo adequado = teste pulado).
add_executable(test_spirv tests/test_spirv.c)
target_link_libraries(test_spirv PRIVATE snam snam_flags)
set(SNAM_SPV_DIR ${CMAKE_CURRENT_BINARY_DIR}/spv)
file(MAKE_DIRECTORY ${SNAM_SPV_DIR})
add_test(NAME spirv COMMAND test_spirv ${SNAM_SPV_DIR})
set_tests_properties(spirv PROPERTIES FIXTURES_SETUP spv_files)
find_program(SPIRV_VAL spirv-val)
if(SPIRV_VAL)
  foreach(m poly poly_relaxed poly_denorm tri_grid tri_buffer random0 random1 random2 random3 random4 random5 random6 random7)
    add_test(NAME spirv_val_${m} COMMAND ${SPIRV_VAL} --target-env vulkan1.1 ${SNAM_SPV_DIR}/${m}.spv)
    set_tests_properties(spirv_val_${m} PROPERTIES FIXTURES_REQUIRED spv_files)
  endforeach()
endif()
find_package(Vulkan QUIET)
if(Vulkan_FOUND)
  add_executable(test_vk_spirv tests/test_vk_spirv.c)
  target_link_libraries(test_vk_spirv PRIVATE snam snam_flags Vulkan::Vulkan)
  add_test(NAME vk_spirv COMMAND test_vk_spirv)
  set_tests_properties(vk_spirv PROPERTIES SKIP_RETURN_CODE 77)
  if(SNAM_SANITIZE)
    # O loader/ICD do Vulkan vaza memória por conta própria dentro de
    # vkCreateInstance. Os vazamentos do emissor já são checados em test_spirv.
    set_tests_properties(vk_spirv PROPERTIES ENVIRONMENT "ASAN_OPTIONS=detect_leaks=0")
  endif()
endif()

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
  add_executable(bench_terrain bench/bench_terrain.c)
  target_link_libraries(bench_terrain PRIVATE snam_flags)
  target_include_directories(bench_terrain PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
  add_executable(bench_vertex integrations/soh/bench_vertex.c)
  target_link_libraries(bench_vertex PRIVATE snam_flags)
  if(M_LIB)
    target_link_libraries(bench_vertex PRIVATE ${M_LIB})
  endif()
  add_executable(bench_mesh bench/bench_mesh.c)
  target_link_libraries(bench_mesh PRIVATE snam snam_flags)
endif()

# Fuzzing diferencial: o ctest roda uma passada curta e determinística.
# Rodada longa: ./fuzz_diff 0 <semente> <segundos>
add_executable(fuzz_diff fuzz/fuzz_diff.c)
target_link_libraries(fuzz_diff PRIVATE snam snam_flags)
add_test(NAME fuzz_diff COMMAND fuzz_diff 2000 1)

# Integração com o OrcaSlicer (integrations/orca).
add_subdirectory(integrations/orca)
