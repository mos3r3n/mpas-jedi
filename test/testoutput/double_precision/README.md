# Double-precision reference outputs

Reference outputs of the ctests for an MPAS-JEDI build with `MPAS_DOUBLE_PRECISION=ON`.
`test/CMakeLists.txt` links the build's `testoutput/<name>.ref` to this directory in a
double-precision build, and to `testoutput/` in a single-precision build.

The files were first copied from the single-precision references (placeholders): regenerate
them in a double-precision build with `RECALIBRATE_CTEST_REFS` set to `ON` in
`test/CMakeLists.txt` (the `cp` of each recalibration writes through the link into this
directory), then set it back to `OFF`.
