# calculisto::h2o
A C++20 header-only library of models of the properties of water: the
equation of state of Zhang and Duan (2005), and the dielectric constants of
Johnson and Norton (1991), Sverjensky et al. (2014), and Uematsu and Franck
(1980).

## Contents
The headers are in `include/calculisto/h2o`, and the names in
`calculisto::thermodynamics::h2o`, a namespace for each model:
- `zhang_duan_2005.hpp`: the equation of state of water of Zhang and Duan
  (2005), in density and temperature (`zhang_duan_2005`);
  `zhang_duan_2005_inverse.hpp`: the density and the molar volume, in
  pressure and temperature, found by Brent's method
  (`zhang_duan_2005_inverse`).
- `johnson_norton_1991.hpp`, `sverjensky_2014.hpp`, `uematsu_franck_1980.hpp`:
  dielectric constants of water, in density and temperature
  (`johnson_norton_1991::relative_permittivity_dt`, ...).

The header `h2o.hpp` includes them all.

The formulations of the IAPWS are in the [iapws][iapws] library, under
`calculisto::thermodynamics::h2o::iapws`.

## Usage
The units are those of the SI: K, Pa, kg/m3, m3/mol.

```cpp
#include <calculisto/h2o/h2o.hpp>
#include <cstdio>
    namespace
h2o = calculisto::thermodynamics::h2o;

    int
main ()
{
    // The density of water at 500 °C and 500 MPa, and its relative
    // permittivity (its dielectric constant).
        auto const
    T = 273.15 + 500.; // K
        auto const
    density = h2o::zhang_duan_2005_inverse::density_pt (500e6, T);
    std::printf (
          "density: %.2f kg/m3, relative permittivity: %.3f\n"
        , density
        , h2o::johnson_norton_1991::relative_permittivity_dt (density, T)
    );
}
```
prints `density: 866.60 kg/m3, relative permittivity: 19.370`.

## Dependencies
- A C++20 compiler. gcc 13 rejects the functions that find the density
  (`zhang_duan_2005_inverse::density_pt (p, t)`).
- The [root_finding][root_finding] library, version 0.2, with its
  dependency, the [automatic_differentiation][ad] library. With CMake, if
  they aren't installed, CMake downloads them.
- [CMake](https://cmake.org) 3.25 or later, to install the library or run the
  tests.
- To run the tests, the [doctest](https://github.com/doctest/doctest) library,
  version 2.5 or later, the [finite_difference][fd] library, version 0.1.1 or
  later, and the [iapws][iapws] library, version 0.2. If they aren't
  installed, CMake downloads them.

## Installation
This is a header-only library. It can be used in any of these ways:
- copy the `include` directory where your compiler can find it, with those of
  its dependencies;
- from a CMake project, with `add_subdirectory` or `FetchContent`, then link to
  the `calculisto::h2o` target;
- install it with CMake:
  ```
  cmake --preset dev
  cmake --install build/dev --prefix <directory>
  ```
  then, from a CMake project:
  ```cmake
  find_package (calculisto_h2o 0.1 REQUIRED)
  target_link_libraries (<target> PRIVATE calculisto::h2o)
  ```
  adding `<directory>` to `CMAKE_PREFIX_PATH` if it isn't a standard location.
  If CMake downloaded root_finding, it is installed too, in the same
  directory.

## Tests
To configure, build and run the tests with the default compiler, execute
```
cmake --workflow --preset dev
```
in the root directory of the project. The tests are compiled with warnings as
errors, and run with the address sanitizer and, except with MSVC and clang-cl,
the undefined behavior sanitizer. They also check that the installed library
can be used with `find_package`. They compare the models with the values of
their papers, and the dielectric constant of Johnson and Norton (1991) with
values computed by SUPCRT92.

With clang-cl, the address sanitizer doesn't detect the use of the stack after
a return: its instrumentation crashes a function whose catch handler is left
by an exception ([llvm/llvm-project#215376][215376]).

Other presets select a compiler: `gcc`, `clang`, `clang-libcxx`, and on
Windows `msvc` and `clang-cl`. `cmake --list-presets=workflow` lists them.

## License
SPDX-License-Identifier: AGPL-3.0-or-later

## Affiliation
This material is developed by the Numerical Modelling platform at the
Institut des Sciences de la Terre d'Orléans (https://www.isto-orleans.fr),
a joint laboratory of the University of Orléans (https://www.univ-orleans.fr),
the french National Center For Scientific Research (https://www.cnrs.fr) and
the french Geological Survey (https://www.brgm.fr).

[![logo ISTO][isto-logo]][isto] &emsp;
[![logo CNRS][cnrs-logo]][cnrs] &emsp;
[![logo UO][uo-logo]][uo] &emsp;
[![logo BRGM][brgm-logo]][brgm]

[isto-logo]: https://calcul-isto.cnrs-orleans.fr/logos/isto-156.png
[isto]: https://www.isto-orleans.fr
[cnrs-logo]: https://calcul-isto.cnrs-orleans.fr/logos/cnrs-128.png
[cnrs]: https://www.cnrs.fr
[uo-logo]: https://calcul-isto.cnrs-orleans.fr/logos/uo-128.png
[uo]: https://www.univ-orleans.fr
[brgm-logo]: https://calcul-isto.cnrs-orleans.fr/logos/brgm-256.png
[brgm]: https://www.brgm.fr
[root_finding]: https://github.com/calculisto/root_finding
[iapws]: https://github.com/calculisto/iapws
[ad]: https://github.com/calculisto/automatic_differentiation
[fd]: https://github.com/calculisto/finite_difference
[215376]: https://github.com/llvm/llvm-project/issues/215376
