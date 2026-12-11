#include <calculisto/h2o/h2o.hpp>
#include <cmath>
    namespace
zhang_duan_2005_inverse =
    calculisto::thermodynamics::h2o::zhang_duan_2005_inverse;

    int
main ()
{
    // The molar volume of Zhang and Duan's model at 773.15 K and 1500 MPa,
    // found with root_finding (the dependency): within the maximum error
    // of the model reported by the paper (1.75 %) from the volume of its
    // Table 6, 16.37 cm3/mol.
        auto const
    volume = zhang_duan_2005_inverse::molar_volume_pt (1500e6, 773.15);
        auto const
    reference = 16.37e-6; // m3/mol
    return std::fabs (volume - reference) <= 1.75e-2 * reference ? 0 : 1;
}
