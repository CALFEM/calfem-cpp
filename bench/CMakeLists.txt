# Benchmark programs (CALFEM_BUILD_BENCHMARKS). See README.md in this directory.

add_executable(cantilever3d cantilever3d.cpp common.h)
target_link_libraries(cantilever3d PRIVATE calfem::calfem)
# The serial baseline must be serial: no threads inside Eigen
target_compile_definitions(cantilever3d PRIVATE EIGEN_DONT_PARALLELIZE)
set_target_properties(cantilever3d PROPERTIES FOLDER bench)

# Smoke test: a small problem with all three solvers, which must converge and agree
if(CALFEM_BUILD_TESTS)
    add_test(NAME bench_cantilever3d_smoke
             COMMAND cantilever3d --size 2 --solver cg,mf,direct --tol 1e-10 --kernel-time 0 --quiet)
    add_test(NAME bench_cantilever3d_map
             COMMAND cantilever3d --nx 6 --ny 2 --nz 2 --solver cg,direct --assembly map --tol 1e-10
                     --kernel-time 0 --quiet)
endif()
