#pragma once
#include <concepts>
#include <cmath>

// Dielectric constant of water of Sverjensky et al. (2014), that of their
// Deep Earth Water (DEW) model (eq. 8 and Table 1 of the paper): ln epsilon
// is linear in the logarithm of the density, with a slope and an intercept in
// T and sqrt (T) (T in Celsius, density in g/cm3), fitted with the densities
// of Zhang and Duan (2005) (zhang_duan_2005.hpp). Empirical, to be used from
// 100 to 1200 C, at 1 kbar or more (and not below 1 kbar above 500 C), up to
// 60 kbar.
//
// D. A. Sverjensky, B. Harrison and D. Azzolini (2014), Water in the deep
// Earth: the dielectric constant and the solubilities of quartz and corundum
// to 60 kb and 1200 C, Geochim. Cosmochim. Acta 129, 125,
// https://doi.org/10.1016/j.gca.2013.12.019

    namespace
calculisto::thermodynamics::h2o::sverjensky_2014
{
    namespace
detail
{
        inline constexpr auto
    a_1 = -1.576377e-3;
        inline constexpr auto
    a_2 =  6.810288e-2;
        inline constexpr auto
    a_3 =  7.548755e-1;
        inline constexpr auto
    b_1 = -8.016651e-5;
        inline constexpr auto
    b_2 = -6.871618e-2;
        inline constexpr auto
    b_3 =  4.747973;
} // namespace detail

    constexpr auto
relative_permittivity_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        using std::exp, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
    return exp (B) * pow (D, A);
}

    constexpr auto
d_relative_permittivity_d_density_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        using std::exp, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
    return exp (B) * A * pow (D, A - 1) * 1e-3;
}
    constexpr auto
d2_relative_permittivity_d_density2_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        using std::exp, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
    return A * (A - 1) * exp (B) * pow (D, A - 2) * 1e-6;
}
    constexpr auto
d_relative_permittivity_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        using std::exp, std::log, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
        auto const
    dA = a_1 + a_2 / 2 / sqrt (T);
        auto const
    dB = b_1 + b_2 / 2 / sqrt (T);
    return exp (B) * pow (D, A) * (dA * log (D) + dB);
}
    constexpr auto
d2_relative_permittivity_d_temperature2_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        using std::exp, std::log, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
        auto const
    dA = a_1 + a_2 / 2 / sqrt (T);
        auto const
    dB = b_1 + b_2 / 2 / sqrt (T);
        auto const
    d2A = - a_2 / 4 / pow (T, 1.5);
        auto const
    d2B = - b_2 / 4 / pow (T, 1.5);
    return
          exp (B)
        * pow (D, A)
        * (pow (dA * log (D) + dB, 2) + d2A * log (D) + d2B)
    ;
}
    constexpr auto
d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        using std::exp, std::log, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
        auto const
    dA = a_1 + a_2 / 2 / sqrt (T);
        auto const
    dB = b_1 + b_2 / 2 / sqrt (T);
    return exp (B) * pow (D, A) / D * (A * (dA * log (D) + dB) + dA) * 1e-3;
}
    constexpr auto
d_relative_permittivity_d_pressure_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
    , std::floating_point auto const& d_density_d_pressure_at_temperature
) noexcept {
    return
          d_density_d_pressure_at_temperature
        * d_relative_permittivity_d_density_at_temperature_dt (
              density
            , temperature
          );
}

    constexpr auto
d_relative_permittivity_d_temperature_at_pressure_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
    , std::floating_point auto const& d_density_d_temperature_at_pressure
) noexcept {
    return
          d_relative_permittivity_d_temperature_at_density_dt (
                density
              , temperature
          )
        + d_relative_permittivity_d_density_at_temperature_dt (
              density
            , temperature
          )
        * d_density_d_temperature_at_pressure
    ;
}
    constexpr auto
d2_relative_permittivity_d_temperature2_at_pressure_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
    , std::floating_point auto const& d_density_d_temperature_at_pressure
    , std::floating_point auto const&
          d_density_d_temperature_at_pressure_d_temperature_at_density
    , std::floating_point auto const&
          d_density_d_temperature_at_pressure_d_density_at_temperature
) noexcept {
        using std::pow;
    return
          d2_relative_permittivity_d_temperature2_at_density_dt (
                density
              , temperature
          )
        + 2
        * d_density_d_temperature_at_pressure
        * d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
              density
            , temperature
          )
        + d_relative_permittivity_d_density_at_temperature_dt (
              density
            , temperature
          )
        * d_density_d_temperature_at_pressure_d_temperature_at_density
        + pow (d_density_d_temperature_at_pressure, 2)
        * d2_relative_permittivity_d_density2_at_temperature_dt (
              density
            , temperature
          )
        + d_density_d_temperature_at_pressure
        * d_relative_permittivity_d_density_at_temperature_dt (
              density
            , temperature
          )
        * d_density_d_temperature_at_pressure_d_density_at_temperature
    ;
}
} // namespace calculisto::thermodynamics::h2o::sverjensky_2014
