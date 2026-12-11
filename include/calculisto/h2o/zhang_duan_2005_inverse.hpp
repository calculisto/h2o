#pragma once
#include "zhang_duan_2005.hpp"
#include "detail/value.hpp"
#include <calculisto/root_finding/root_finding.hpp>
#include <concepts>
#include <stdexcept>

// The density and the molar volume of the equation of state of water of
// Zhang and Duan (2005) (zhang_duan_2005.hpp), at pressure and temperature.
//
// Z. Zhang and Z. Duan (2005), Prediction of the PVT properties of water over
// wide range of temperatures and pressures from molecular dynamics
// simulation, Phys. Earth Planet. Inter. 149, 335,
// https://doi.org/10.1016/j.pepi.2004.11.003

    namespace
calculisto::thermodynamics::h2o::zhang_duan_2005_inverse
{
// The functions that find roots take root_finding's info as an argument:
// its names are part of the interface, in this namespace (e.g.
// density_pt (p, t, zhang_duan_2005_inverse::info::evaluations)).
        using
    calculisto::root_finding::info_t;
        using
    calculisto::root_finding::info_tag_t;
        namespace
    info = calculisto::root_finding::info;

// The liquid branch of the isotherm doesn't reach the pressure: with the
// pressure and the temperature, in the type of the computation.
    template <class Value>
    struct
no_liquid_root_e
    : std::runtime_error
{
    no_liquid_root_e (
          Value const& pressure_value
        , Value const& temperature_value
    )
        : std::runtime_error {
              "zhang_duan_2005_inverse::density_pt: the liquid branch of the"
              " isotherm doesn't reach the pressure"
          }
        , pressure { pressure_value }
        , temperature { temperature_value }
    {}
        Value
    pressure;
        Value
    temperature;
};

    namespace
detail
{
    // A bracket of the root on the liquid branch, and the number of
    // evaluations of the pressure it took.
        template <class Value>
        struct
    liquid_bracket_t
    {
            Value
          low
        , high
        ;
            int
        evaluation_count;
    };

        auto
    liquid_bracket_pt (auto const& pressure, auto const& temperature)
    {
            using
              zhang_duan_2005::pressure_dt
            , zhang_duan_2005::d_pressure_d_density_at_temperature_dt
            ;
            using
        value_t = h2o::detail::value_t <
              decltype (pressure)
            , decltype (temperature)
        >;
            int
        count = 0;
            auto
        f = [&] (value_t const& density)
        {
            ++count;
            return pressure_dt (density, temperature) - pressure;
        };
            auto
        slope = [&] (value_t const& density)
        {
            ++count;
            return d_pressure_d_density_at_temperature_dt (
                  density
                , temperature
            );
        };
        // An end of the branch, between a and b where the slope changes sign.
            auto const
        branch_end = [&] (value_t const& a, value_t const& b)
        {
            return root_finding::brent (slope, a, b);
        };
            constexpr auto
        step = 1.5;
        // From 1200 kg/m3, 100 steps reach 4.8e20 and 3e-15 kg/m3.
            constexpr auto
        max_steps = 100;
            auto
        near = value_t { 1200 };
        if (not (slope (near) > 0))
        {
            throw no_liquid_root_e <value_t> { pressure, temperature };
        }
        if (f (near) < 0)
        {
            for (auto i = 0; i < max_steps; ++i)
            {
                    auto const
                far = near * step;
                if (not (slope (far) > 0))
                {
                        auto const
                    maximum = branch_end (near, far);
                    if (not (f (maximum) > 0))
                    {
                        throw no_liquid_root_e <value_t> {
                              pressure
                            , temperature
                        };
                    }
                    return liquid_bracket_t <value_t> { near, maximum, count };
                }
                if (not (f (far) < 0))
                {
                    return liquid_bracket_t <value_t> { near, far, count };
                }
                near = far;
            }
        }
        else
        {
            for (auto i = 0; i < max_steps; ++i)
            {
                    auto const
                far = near / step;
                if (not (slope (far) > 0))
                {
                        auto const
                    minimum = branch_end (far, near);
                    if (not (f (minimum) < 0))
                    {
                        throw no_liquid_root_e <value_t> {
                              pressure
                            , temperature
                        };
                    }
                    return liquid_bracket_t <value_t> { minimum, near, count };
                }
                if (not (f (far) > 0))
                {
                    return liquid_bracket_t <value_t> { far, near, count };
                }
                near = far;
            }
        }
        throw no_liquid_root_e <value_t> { pressure, temperature };
    }
} // namespace detail

// The density (kg/m3) and the molar volume (m3/mol) at pressure P (Pa) and
// temperature T (K), on the liquid branch of the isotherm, where the pressure
// rises with the density: from the minimum of the loop below about 700 K (or
// from zero density above) to a maximum at high density (1567 kg/m3 at
// 273.15 K, more at higher temperatures), beyond which the pressure decreases,
// with no physical meaning. The root is bracketed on that branch, starting
// from 1200 kg/m3 (on it from 186 to 6000 K), then found by Brent's method,
// with the given options and info: the info counts every evaluation of the
// pressure, including those of the bracketing. Throws no_liquid_root_e where
// the branch doesn't reach P: above its maximum at low temperatures (e.g.
// above 2.5 GPa at 273.15 K), and below the minimum of the loop, where only
// a vapour exists (between about 600 and 700 K, up to a few MPa). The model
// is meant for 273.15 K and 100 MPa to 2000 K and 20 GPa.
    template <
          info_tag_t InfoTag = info::tag::none
        , std::floating_point Pressure
        , std::floating_point Temperature
        , class Value = h2o::detail::value_t <Pressure, Temperature>
    >
        // Value is deduced from options of another type: reject them.
        requires std::same_as <
              Value
            , h2o::detail::value_t <Pressure, Temperature>
        >
    auto
density_pt (
      Pressure const& pressure
    , Temperature const& temperature
    , root_finding::brent_options_t <Value, Value> const& options = {}
    , info_t <InfoTag> info = info::none
){
        using zhang_duan_2005::pressure_dt;
        auto const
    bracket = detail::liquid_bracket_pt (pressure, temperature);
        auto
    r = root_finding::brent (
          [&] (Value const& density)
          {
            return pressure_dt (density, temperature) - pressure;
          }
        , bracket.low
        , bracket.high
        , options
        , info
    );
    if constexpr (InfoTag == info::tag::evaluations)
    {
        r.second.evaluation_count += bracket.evaluation_count;
    }
    return r;
}
    template <info_tag_t InfoTag>
    auto
density_pt (
      std::floating_point auto const& pressure
    , std::floating_point auto const& temperature
    , info_t <InfoTag> info
){
    return density_pt (pressure, temperature, {}, info);
}

// The options and the info are those of the density.
    template <
          info_tag_t InfoTag = info::tag::none
        , std::floating_point Pressure
        , std::floating_point Temperature
        , class Value = h2o::detail::value_t <Pressure, Temperature>
    >
        // Value is deduced from options of another type: reject them.
        requires std::same_as <
              Value
            , h2o::detail::value_t <Pressure, Temperature>
        >
    auto
molar_volume_pt (
      Pressure const& pressure
    , Temperature const& temperature
    , root_finding::brent_options_t <Value, Value> const& options = {}
    , info_t <InfoTag> info = info::none
){
        using zhang_duan_2005::molar_mass;
        auto
    r = density_pt (pressure, temperature, options, info);
    if constexpr (InfoTag == info::tag::none)
    {
        return molar_mass * 1e-3 / r;
    }
    else
    {
        r.first = molar_mass * 1e-3 / r.first;
        return r;
    }
}
    template <info_tag_t InfoTag>
    auto
molar_volume_pt (
      std::floating_point auto const& pressure
    , std::floating_point auto const& temperature
    , info_t <InfoTag> info
){
    return molar_volume_pt (pressure, temperature, {}, info);
}
} // namespace calculisto::thermodynamics::h2o::zhang_duan_2005_inverse
