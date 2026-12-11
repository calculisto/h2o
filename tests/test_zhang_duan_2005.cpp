#include <doctest/doctest.h>
#include "accepts.hpp"
#include "test_tools.hpp"
#include <calculisto/finite_difference/finite_difference.hpp>
#include <calculisto/h2o/zhang_duan_2005.hpp>
#include <cmath>
    using namespace calculisto::thermodynamics::h2o::zhang_duan_2005;

// The functions have no precondition: they don't throw.
    namespace
zhang_duan_2005_noexcept_test
{
        namespace
    m = calculisto::thermodynamics::h2o::zhang_duan_2005;
    static_assert (noexcept (m::pressure_dt (1000., 300.)));
    static_assert (noexcept (
        m::d_pressure_d_density_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_pressure_d_temperature_at_density_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d2_pressure_d_density2_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d2_pressure_d_temperature2_at_density_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              1000.
            , 300.
        )
    ));
    static_assert (noexcept (
        m::d_density_d_pressure_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_density_d_temperature_at_pressure_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              1000.
            , 300.
        )
    ));
    static_assert (noexcept (
        m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              1000.
            , 300.
        )
    ));
} // namespace zhang_duan_2005_noexcept_test

// The functions take floating-point arguments only.
    namespace
zhang_duan_2005_argument_types_test
{
        namespace
    m = calculisto::thermodynamics::h2o::zhang_duan_2005;
    static_assert (CALCULISTO_H2O_ACCEPTS (double, m::pressure_dt (x, x)));
    static_assert (CALCULISTO_H2O_ACCEPTS (float, m::pressure_dt (x, x)));
    static_assert (CALCULISTO_H2O_ACCEPTS (long double, m::pressure_dt (x, x)));
    static_assert (not CALCULISTO_H2O_ACCEPTS (int, m::pressure_dt (x, 1.)));
    static_assert (not CALCULISTO_H2O_ACCEPTS (int, m::pressure_dt (1., x)));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          double
        , m::d_pressure_d_density_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          float
        , m::d_pressure_d_density_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          long double
        , m::d_pressure_d_density_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_pressure_d_density_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_pressure_d_density_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          double
        , m::d_pressure_d_temperature_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          float
        , m::d_pressure_d_temperature_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          long double
        , m::d_pressure_d_temperature_at_density_dt (x, x)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_pressure_d_temperature_at_density_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_pressure_d_temperature_at_density_dt (1., x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          double
        , m::d2_pressure_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          float
        , m::d2_pressure_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          long double
        , m::d2_pressure_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d2_pressure_d_density2_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d2_pressure_d_density2_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          double
        , m::d2_pressure_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          float
        , m::d2_pressure_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          long double
        , m::d2_pressure_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d2_pressure_d_temperature2_at_density_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d2_pressure_d_temperature2_at_density_dt (1., x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          double
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          float
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          long double
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              1.
            , x
          )
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          double
        , m::d_density_d_pressure_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          float
        , m::d_density_d_pressure_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          long double
        , m::d_density_d_pressure_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_density_d_pressure_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_density_d_pressure_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          double
        , m::d_density_d_temperature_at_pressure_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          float
        , m::d_density_d_temperature_at_pressure_dt (x, x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          long double
        , m::d_density_d_temperature_at_pressure_dt (x, x)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_dt (1., x)
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          double
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          float
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          long double
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              1.
            , x
          )
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          double
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          float
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_H2O_ACCEPTS (
          long double
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              x
            , x
          )
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_H2O_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              1.
            , x
          )
    ));
} // namespace zhang_duan_2005_argument_types_test

    namespace
zhang_duan_2005_test
{
        using
    calculisto::finite_difference::check_derivative;

    // The functions of density and temperature, of doubles.
        auto const
    pressure_of = [] (double D, double T)
    {
        return pressure_dt (D, T);
    };
        auto const
    d_pressure_d_density = [] (double D, double T)
    {
        return d_pressure_d_density_at_temperature_dt (D, T);
    };
        auto const
    d_pressure_d_temperature = [] (double D, double T)
    {
        return d_pressure_d_temperature_at_density_dt (D, T);
    };
        auto const
    d2_pressure_d_density2 = [] (double D, double T)
    {
        return d2_pressure_d_density2_at_temperature_dt (D, T);
    };
        auto const
    d2_pressure_d_temperature2 = [] (double D, double T)
    {
        return d2_pressure_d_temperature2_at_density_dt (D, T);
    };
        auto const
    d2_pressure_d_density_d_temperature = [] (double D, double T)
    {
        return
            d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
                  D
                , T
            );
    };
        auto const
    d_density_d_temperature = [] (double D, double T)
    {
        return d_density_d_temperature_at_pressure_dt (D, T);
    };
        auto const
    d_density_d_temperature_d_temperature = [] (double D, double T)
    {
        return
            d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
                  D
                , T
            );
    };
        auto const
    d_density_d_temperature_d_density = [] (double D, double T)
    {
        return
            d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
                  D
                , T
            );
    };

    // The range of Table 6, 523 to 4273 K and 0.1 to 50 GPa (densities from 48
    // to 1941 kg/m3), and down to 273.15 K.
        constexpr double
    temperatures[] { 273.15, 573.15, 1073.15, 2273.15, 4273.15 };
        constexpr double
    densities[] { 200., 600., 1000., 1400., 1800. };
} // namespace zhang_duan_2005_test

TEST_CASE("zhang_duan_2005: derivatives of z")
{
        using namespace zhang_duan_2005_test;
        using namespace detail;
    for (auto const temperature: temperatures)
    for (auto const density: densities)
    {
            auto const
        dr = density / 1e3 / critical_density;
            auto const
        tr = critical_temperature / temperature;
        CAPTURE(dr);
        CAPTURE(tr);
        CHECK(check_derivative <1> (
              z_dr_tr <double, double>
            , d_z_d_tr_at_dr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <0> (
              z_dr_tr <double, double>
            , d_z_d_dr_at_tr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <1> (
              d_z_d_tr_at_dr_dr_tr <double, double>
            , d2_z_d_tr2_at_dr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <0> (
              d_z_d_dr_at_tr_dr_tr <double, double>
            , d2_z_d_dr2_at_tr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <1> (
              d_z_d_dr_at_tr_dr_tr <double, double>
            , d_z_d_dr_at_tr_d_tr_at_dr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <0> (
              d_z_d_tr_at_dr_dr_tr <double, double>
            , d_z_d_dr_at_tr_d_tr_at_dr_dr_tr <double, double>
            , dr
            , tr
        ));
    }
}

TEST_CASE("zhang_duan_2005: derivatives at D and T")
{
        using namespace zhang_duan_2005_test;
    for (auto const temperature: temperatures)
    for (auto const density: densities)
    {
        CAPTURE(temperature);
        CAPTURE(density);
        CHECK(check_derivative <0> (
              pressure_of
            , d_pressure_d_density
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              pressure_of
            , d_pressure_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <0> (
              d_pressure_d_density
            , d2_pressure_d_density2
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              d_pressure_d_temperature
            , d2_pressure_d_temperature2
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              d_pressure_d_density
            , d2_pressure_d_density_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <0> (
              d_pressure_d_temperature
            , d2_pressure_d_density_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              d_density_d_temperature
            , d_density_d_temperature_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <0> (
              d_density_d_temperature
            , d_density_d_temperature_d_density
            , density
            , temperature
        ));
    }
}
