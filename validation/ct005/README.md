# CT-005 native emission regression

From the repository root, configure the optional probe with CMake 3.19 or later.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_PROJECT_INCLUDE="$PWD/validation/ct005/enable.cmake"
cmake --build build --target ct005_native_check
OMP_NUM_THREADS=1 ./build/ct005_native_check
```

The probe toggles the perturbation of the chosen emission operator while
preserving the background selection. An independent central difference
displaces the fitted local temperature and ion density and shifts the
input and output spectrum with the native boost matrix. The comparison
covers the evolution RHS, the full observer-basis LOS source, and the
analytic Jacobian. It includes emission off and checks the scattering-limit
approximation on the alternate LOS path. Pass a single `xc_treatment` name
as an argument to select that mode.

The probe checks the response of the reduced model at the tested states.
The low-redshift BR cases exercise the code and its switches even where
the effective BR rate is a poor approximation to physical thermalization.
