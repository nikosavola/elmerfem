include(test_macros)
file(COPY ELMERSOLVER_STARTINFO case.sif tinycube.msh DESTINATION "${CMAKE_CURRENT_BINARY_DIR}")
add_elmer_test(VectorHelmholtzP2Multiplier LABELS complex_eigen eigen)
