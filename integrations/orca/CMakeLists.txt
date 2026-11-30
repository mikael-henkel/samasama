# SNAM no OrcaSlicer: corte exato de triângulos (snam_slice) e o benchmark
# contra o caminho em float do Orca. O benchmark precisa de C++ e Eigen 3;
# sem eles, só a biblioteca e o teste são compilados.
add_library(snam_slice STATIC snam_slice.c)
target_include_directories(snam_slice PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(snam_slice PUBLIC snam PRIVATE snam_flags)

add_executable(test_slice test_slice.c)
target_link_libraries(test_slice PRIVATE snam_slice snam_flags)
add_test(NAME slice COMMAND test_slice)

include(CheckLanguage)
check_language(CXX)
if(SNAM_BENCH AND CMAKE_CXX_COMPILER)
  enable_language(CXX)
  find_package(Eigen3 3.3 QUIET NO_MODULE)
  if(TARGET Eigen3::Eigen)
    # O mesmo código do Orca em dois builds: sem FMA (padrão do x86-64) e com
    # FMA e contração livre, como em -march=native ou no ARM.
    add_library(orca_ref_plain OBJECT orca_ref.cpp)
    target_compile_definitions(orca_ref_plain PRIVATE ORCA_REF_NS=orca_plain)
    target_compile_options(orca_ref_plain PRIVATE -ffp-contract=off)
    add_library(orca_ref_fma OBJECT orca_ref.cpp)
    target_compile_definitions(orca_ref_fma PRIVATE ORCA_REF_NS=orca_fma)
    target_compile_options(orca_ref_fma PRIVATE -march=x86-64-v3 -ffp-contract=fast)
    foreach(t orca_ref_plain orca_ref_fma)
      target_link_libraries(${t} PRIVATE Eigen3::Eigen)
      set_target_properties(${t} PROPERTIES CXX_STANDARD 17)
    endforeach()
    add_executable(bench_slice bench_slice.cpp $<TARGET_OBJECTS:orca_ref_plain> $<TARGET_OBJECTS:orca_ref_fma>)
    target_link_libraries(bench_slice PRIVATE snam_slice)
    set_target_properties(bench_slice PROPERTIES CXX_STANDARD 17)
  else()
    message(STATUS "SNAM: Eigen 3 não encontrado, bench_slice fica de fora")
  endif()
endif()
