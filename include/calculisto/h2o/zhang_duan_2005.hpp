#pragma once
#include <concepts>
#include <cmath>

// Equation of state of water of Zhang and Duan (2005) (eqs. 9 to 12 and
// Table 5 of the paper): the compressibility factor Z = P V / (R T), a virial
// form in the reduced volume and temperature, with its own critical
// temperature (647.25 K), critical volume (55.9480373 cm3/mol) and gas
// constant (83.14467 cm3 bar/K/mol). Fitted to molecular dynamics simulations
// and to the experimental data of the liquid, from 273.15 K and 100 MPa to
// about 2000 K and 20 GPa.
//
// Z. Zhang and Z. Duan (2005), Prediction of the PVT properties of water over
// wide range of temperatures and pressures from molecular dynamics
// simulation, Phys. Earth Planet. Inter. 149, 335,
// https://doi.org/10.1016/j.pepi.2004.11.003

    namespace
calculisto::thermodynamics::h2o::zhang_duan_2005
{
    inline constexpr auto
critical_temperature = 647.25; // K
    inline constexpr auto
critical_molar_volume = 55.9480373; // cm3/mol
    inline constexpr auto
molar_gas_constant = 83.14467; // cm3.bar/K/mol
    inline constexpr auto
molar_mass = 18.01528; // g/mol
    inline constexpr auto
critical_density = molar_mass / critical_molar_volume; // g/cm3

    namespace
detail
{
        inline constexpr auto
    a_1 = 3.49824207e-01;
        inline constexpr auto
    a_2 = -2.91046273e+00;
        inline constexpr auto
    a_3 = 2.00914688e+00;
        inline constexpr auto
    a_4 = 1.12819964e-01;
        inline constexpr auto
    a_5 = 7.48997714e-01;
        inline constexpr auto
    a_6 = -8.73207040e-01;
        inline constexpr auto
    a_7 = 1.70609505e-02;
        inline constexpr auto
    a_8 = -1.46355822e-02;
        inline constexpr auto
    a_9 = 5.79768283e-02;
        inline constexpr auto
    a_10 = -8.41246372e-04;
        inline constexpr auto
    a_11 = 4.95186474e-03;
        inline constexpr auto
    a_12 = -9.16248538e-03;
        inline constexpr auto
    a_13 = -1.00358152e-01;
        inline constexpr auto
    a_14 = -1.82674744e-03;
        inline constexpr auto
    gamma = 1.05999998e-02;



    constexpr auto
z_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept {
        using std::exp, std::pow;
        using namespace detail;
        auto const
    B = a_1 + a_2 * pow (Tr, 2) + a_3 * pow (Tr, 3);
        auto const
    C = a_4 + a_5 * pow (Tr, 2) + a_6 * pow (Tr, 3);
        auto const
    D = a_7 + a_8 * pow (Tr, 2) + a_9 * pow (Tr, 3);
        auto const
    E = a_10 + a_11 * pow (Tr, 2) + a_12 * pow (Tr, 3);
        auto const
    F = a_13 * Tr;
        auto const
    G = a_14 / Tr;
    return
        1.
        + B * Dr
        + C * pow (Dr, 2)
        + D * pow (Dr, 4)
        + E * pow (Dr, 5)
        + (
              F * pow (Dr, 2)
            + G * pow (Dr, 4)
          )
        * exp (-gamma * pow (Dr, 2))
    ;
}
    constexpr auto
d_z_d_tr_at_dr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept {
        using std::exp, std::pow;
        using namespace detail;
        auto const
    dB = 2 * a_2 * Tr + 3 * a_3 * pow (Tr, 2);
        auto const
    dC = 2 * a_5 * Tr + 3 * a_6 * pow (Tr, 2);
        auto const
    dD = 2 * a_8 * Tr + 3 * a_9 * pow (Tr, 2);
        auto const
    dE = 2 * a_11 * Tr + 3 * a_12 * pow (Tr, 2);
        auto const
    dF = a_13;
        auto const
    dG = - a_14 / pow (Tr, 2);
    return
          dB * Dr
        + dC * pow (Dr, 2)
        + dD * pow (Dr, 4)
        + dE * pow (Dr, 5)
        + pow (Dr, 2) * (
              dF
            + dG * pow (Dr, 2)
          )
        * exp (-gamma * pow (Dr, 2))
    ;
}
    constexpr auto
d_z_d_dr_at_tr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept {
        using std::exp, std::pow;
        using namespace detail;
        auto const
    B = a_1 + a_2 * pow (Tr, 2) + a_3 * pow (Tr, 3);
        auto const
    C = a_4 + a_5 * pow (Tr, 2) + a_6 * pow (Tr, 3);
        auto const
    D = a_7 + a_8 * pow (Tr, 2) + a_9 * pow (Tr, 3);
        auto const
    E = a_10 + a_11 * pow (Tr, 2) + a_12 * pow (Tr, 3);
        auto const
    F = a_13 * Tr;
        auto const
    G = a_14 / Tr;
        auto const
    r =
          B
        + 2 * C * Dr
        + 4 * D * pow (Dr, 3)
        + 5 * E * pow (Dr, 4)
        + (
              2 * F * Dr * (1 - gamma * pow (Dr, 2))
            + 2 * G * pow (Dr, 3) * (2 - gamma * pow (Dr, 2))
          )
        * exp (-gamma * pow (Dr, 2))
    ;
    return r;
}
    constexpr auto
d2_z_d_tr2_at_dr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept {
        using std::exp, std::pow;
        using namespace detail;
        auto const
    d2B = 2 * a_2 + 6 * a_3 * Tr;
        auto const
    d2C = 2 * a_5 + 6 * a_6 * Tr;
        auto const
    d2D = 2 * a_8 + 6 * a_9 * Tr;
        auto const
    d2E = 2 * a_11 + 6 * a_12 * Tr;
        auto const
    d2F = 0.;
        auto const
    d2G = 2 * a_14 / pow (Tr, 3);
    return
          d2B * Dr
        + d2C * pow (Dr, 2)
        + d2D * pow (Dr, 4)
        + d2E * pow (Dr, 5)
        + pow (Dr, 2) * (
              d2F
            + d2G * pow (Dr, 2)
          )
        * exp (-gamma * pow (Dr, 2))
    ;
}
    constexpr auto
d_z_d_dr_at_tr_d_tr_at_dr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept {
        using std::exp, std::pow;
        using namespace detail;
        auto const
    dB = 2 * a_2 * Tr + 3 * a_3 * pow (Tr, 2);
        auto const
    dC = 2 * a_5 * Tr + 3 * a_6 * pow (Tr, 2);
        auto const
    dD = 2 * a_8 * Tr + 3 * a_9 * pow (Tr, 2);
        auto const
    dE = 2 * a_11 * Tr + 3 * a_12 * pow (Tr, 2);
        auto const
    dF = a_13;
        auto const
    dG = - a_14 / pow (Tr, 2);
        auto const
    r =
          dB
        + 2 * dC * Dr
        + 4 * dD * pow (Dr, 3)
        + 5 * dE * pow (Dr, 4)
        + (
              2 * dF * Dr * (1 - gamma * pow (Dr, 2))
            + 2 * dG * pow (Dr, 3) * (2 - gamma * pow (Dr, 2))
          )
        * exp (-gamma * pow (Dr, 2))
    ;
    return r;
}
    constexpr auto
d2_z_d_dr2_at_tr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept {
        using std::exp, std::pow;
        using namespace detail;
        auto const
    C = a_4 + a_5 * pow (Tr, 2) + a_6 * pow (Tr, 3);
        auto const
    D = a_7 + a_8 * pow (Tr, 2) + a_9 * pow (Tr, 3);
        auto const
    E = a_10 + a_11 * pow (Tr, 2) + a_12 * pow (Tr, 3);
        auto const
    F = a_13 * Tr;
        auto const
    G = a_14 / Tr;
        auto const
    r =
          2 * C
        + 12 * D * pow (Dr, 2)
        + 20 * E * pow (Dr, 3)
        + (
              2 * F
            + (12 * G - 10 * gamma * F) * pow (Dr, 2)
            + (4 * pow (gamma, 2) * F - 18 * gamma * G) * pow (Dr, 4)
            + 4 * pow (gamma, 2) * G * pow (Dr, 6)
          )
        * exp (-gamma * pow (Dr, 2))
    ;
    return r;
}
} // namespace detail

// The pressure (Pa) and its derivatives at density D (kg/m3) and temperature T
// (K): P = z R T D / M, with z a function of the reduced density
// Dr = D / Dc and the reduced temperature Tr = Tc / T.
    constexpr auto
pressure_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
    return
          detail::z_dr_tr (reduced_density, reduced_temperature)
        * molar_gas_constant
        * temperature
        * density * 1e-3
        / molar_mass
        * 1e5
    ;
}
    constexpr auto
d_pressure_d_density_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
    return
          (
              detail::z_dr_tr (reduced_density, reduced_temperature)
            + reduced_density
            * detail::d_z_d_dr_at_tr_dr_tr (
                  reduced_density
                , reduced_temperature
              )
          )
        * molar_gas_constant
        * temperature
        * 1e-3
        / molar_mass
        * 1e5
    ;
}
    constexpr auto
d_pressure_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
    return
          (
              detail::z_dr_tr (reduced_density, reduced_temperature)
            - reduced_temperature
            * detail::d_z_d_tr_at_dr_dr_tr (
                  reduced_density
                , reduced_temperature
              )
          )
        * molar_gas_constant
        * density * 1e-3
        / molar_mass
        * 1e5
    ;
}
    constexpr auto
d2_pressure_d_density2_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
    return
          (
              2
            * detail::d_z_d_dr_at_tr_dr_tr (
                  reduced_density
                , reduced_temperature
              )
            + reduced_density
            * detail::d2_z_d_dr2_at_tr_dr_tr (
                  reduced_density
                , reduced_temperature
              )
          )
        * molar_gas_constant
        * temperature
        * 1e-3
        / molar_mass
        * 1e5
        * 1e-3
        / critical_density
    ;
}
    constexpr auto
d2_pressure_d_temperature2_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
    return
          reduced_temperature
        * reduced_temperature
        * detail::d2_z_d_tr2_at_dr_dr_tr (reduced_density, reduced_temperature)
        * molar_gas_constant
        * density * 1e-3
        / molar_mass
        * 1e5
        / temperature
    ;
}
    constexpr auto
d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
        auto const
    z = detail::z_dr_tr (reduced_density, reduced_temperature);
        auto const
    d_z_d_dr = detail::d_z_d_dr_at_tr_dr_tr (
          reduced_density
        , reduced_temperature
    );
        auto const
    d_z_d_tr = detail::d_z_d_tr_at_dr_dr_tr (
          reduced_density
        , reduced_temperature
    );
        auto const
    d2_z_d_dr_d_tr = detail::d_z_d_dr_at_tr_d_tr_at_dr_dr_tr (
          reduced_density
        , reduced_temperature
    );
    return
          (
              z
            + reduced_density * d_z_d_dr
            - reduced_temperature * d_z_d_tr
            - reduced_temperature * reduced_density * d2_z_d_dr_d_tr
          )
        * molar_gas_constant
        * 1e-3
        / molar_mass
        * 1e5
    ;
}

// The derivatives of the density, from those of the pressure.
    constexpr auto
d_density_d_pressure_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
    return 1 / d_pressure_d_density_at_temperature_dt (density, temperature);
}
    constexpr auto
d_density_d_temperature_at_pressure_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
    return
        - d_pressure_d_temperature_at_density_dt (density, temperature)
        / d_pressure_d_density_at_temperature_dt (density, temperature)
    ;
}
    constexpr auto
d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        auto const
    d_p_d_t = d_pressure_d_temperature_at_density_dt (density, temperature);
        auto const
    d_p_d_d = d_pressure_d_density_at_temperature_dt (density, temperature);
        auto const
    d2_p_d_t2 = d2_pressure_d_temperature2_at_density_dt (density, temperature);
        auto const
    d2_p_d_d_d_t =
        d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              density
            , temperature
        );
    return - (d2_p_d_t2 * d_p_d_d - d_p_d_t * d2_p_d_d_d_t) / d_p_d_d / d_p_d_d;
}
    constexpr auto
d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept {
        auto const
    d_p_d_t = d_pressure_d_temperature_at_density_dt (density, temperature);
        auto const
    d_p_d_d = d_pressure_d_density_at_temperature_dt (density, temperature);
        auto const
    d2_p_d_d2 = d2_pressure_d_density2_at_temperature_dt (density, temperature);
        auto const
    d2_p_d_d_d_t =
        d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              density
            , temperature
        );
    return - (d2_p_d_d_d_t * d_p_d_d - d_p_d_t * d2_p_d_d2) / d_p_d_d / d_p_d_d;
}

} // namespace calculisto::thermodynamics::h2o::zhang_duan_2005
