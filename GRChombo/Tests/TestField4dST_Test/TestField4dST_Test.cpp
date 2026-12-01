/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#include "Coordinates.hpp"
#include "CouplingAndPotential.hpp"
#include "DimensionDefinitions.hpp"
#include "ModifiedCCZ4RHS.hpp"
#include "ModifiedPunctureGauge.hpp"
#include "Tensor.hpp"
#include "TestField4dST.hpp"
#include "VarsTools.hpp"
#include <cmath>
#include <iostream>

template <class data_t> struct Vars : public CCZ4::Vars<data_t>
{
    data_t phi; // the scalar field
    data_t Pi;  // the curvature of the scalar field
};

typedef ModifiedCCZ4RHS<TestField4dST<CouplingAndPotential>,
                        ModifiedPunctureGauge, FourthOrderDerivatives>
    MyModifiedGravityClass;

namespace
{
using TestTheory = TestField4dST<CouplingAndPotential>;

// With f' = 1 and a vanishing scalar, Pi_dot/lapse should equal the
// spacetime Gauss-Bonnet invariant, independently of the slicing.
bool check_gb_source(const TestTheory &theory,
                     const MyModifiedGravityClass::Vars<double> &vars,
                     const MyModifiedGravityClass::Vars<Tensor<1, double>> &d1,
                     const MyModifiedGravityClass::Diff2Vars<Tensor<2, double>> &d2,
                     const Coordinates<double> &coords,
                     MyModifiedGravityClass::Vars<double> rhs,
                     double expected, const char *label)
{
    MyModifiedGravityClass::Vars<double> advec;
    VarsTools::assign(advec, 0.);
    theory.add_theory_rhs(rhs, vars, d1, d2, advec, coords);
    theory.solve_lhs(rhs, vars, d1, d2, advec, coords);
    const double measured = rhs.Pi / vars.lapse;
    if (std::abs(measured - expected) <= 1.e-10)
        return true;

    std::cout << label << " Gauss-Bonnet source: expected " << expected
              << ", got " << measured << std::endl;
    return false;
}

bool check_analytic_gb_sources(const Coordinates<double> &coords)
{
    CouplingAndPotential::params_t coupling_params{};
    coupling_params.dfdphi = 1.;
    const TestTheory theory{CouplingAndPotential(coupling_params)};

    MyModifiedGravityClass::Vars<double> vars, rhs;
    MyModifiedGravityClass::Vars<Tensor<1, double>> d1;
    MyModifiedGravityClass::Diff2Vars<Tensor<2, double>> d2;
    VarsTools::assign(vars, 0.);
    VarsTools::assign(rhs, 0.);
    VarsTools::assign(d1, 0.);
    VarsTools::assign(d2, 0.);
    FOR(i) { vars.h[i][i] = 1.; }

    // Time-symmetric Schwarzschild data at (r,0,0) in isotropic coordinates.
    // h_ij = delta_ij, chi = psi^-4, psi = 1 + mass/(2r).
    constexpr double mass = 1.;
    constexpr double r = 1.;
    constexpr double psi = 1. + mass / (2. * r);
    vars.chi = std::pow(psi, -4);
    const double chi_prime = 2. * mass * std::pow(psi, -5) / (r * r);
    d1.chi[0] = chi_prime;
    d2.chi[0][0] = -2. * chi_prime / r +
                   5. * mass * mass * std::pow(psi, -6) / std::pow(r, 4);
    d2.chi[1][1] = d2.chi[2][2] = chi_prime / r;
    const double areal_radius = r * psi * psi;
    const double schwarzschild_gb = 48. * mass * mass / std::pow(areal_radius, 6);

    // Geodesic lapse: dtK = 0 and dtA_ij = chi * R_ij. The radial
    // eigenvalue of the spatial Ricci tensor is -2M/R^3, and each
    // tangential eigenvalue is M/R^3.
    vars.lapse = 1.;
    const double ricci_eigenvalue = mass / std::pow(areal_radius, 3);
    rhs.A[0][0] = -2. * ricci_eigenvalue;
    rhs.A[1][1] = rhs.A[2][2] = ricci_eigenvalue;
    const bool geodesic_ok =
        check_gb_source(theory, vars, d1, d2, coords, rhs, schwarzschild_gb,
                        "Schwarzschild (geodesic lapse)");

    // Static lapse on the same slice: dtK = dtA_ij = 0.
    VarsTools::assign(rhs, 0.);
    vars.lapse = 2. / psi - 1.;
    const double lapse_prime = mass / (r * r * psi * psi);
    d1.lapse[0] = lapse_prime;
    d2.lapse[0][0] = lapse_prime * (mass / (r * r * psi) - 2. / r);
    d2.lapse[1][1] = d2.lapse[2][2] = lapse_prime / r;
    const bool static_ok =
        check_gb_source(theory, vars, d1, d2, coords, rhs, schwarzschild_gb,
                        "Schwarzschild (static lapse)");

    // A prescribed spatially flat FLRW metric also checks the dtK term:
    // choose a = H = dH/dt = 1 at the test point. Then K = -3H,
    // A_ij = 0, and the spacetime invariant is 24 H^2 (H^2 + dH/dt).
    VarsTools::assign(d1, 0.);
    VarsTools::assign(d2, 0.);
    vars.lapse = vars.chi = 1.;
    vars.K = -3.;
    rhs.K = -3.;
    const bool flrw_ok =
        check_gb_source(theory, vars, d1, d2, coords, rhs, 48., "Flat FLRW");

    return geodesic_ok && static_ok && flrw_ok;
}
} // namespace

int main(int argc, char *argv[])
{
    int failed = 0;

    CouplingAndPotential::params_t m_coupling_and_potential_params;
    MyModifiedGravityClass::modified_params_t m_modified_ccz4_params;

    MyModifiedGravityClass::Vars<double> rhs;
    MyModifiedGravityClass::Vars<double> vars;
    MyModifiedGravityClass::Vars<Tensor<1, double>> d1;
    MyModifiedGravityClass::Diff2Vars<Tensor<2, double>> d2;
    MyModifiedGravityClass::Vars<double> advec;

#include "values1.hpp" //Including the auto generated file with values

    double dx = 1.;
    double sigma = 1.;
    double cosmological_constant = 0.;

    CCZ4RHS<ModifiedPunctureGauge, FourthOrderDerivatives> basic_ccz4_rhs(
        m_modified_ccz4_params, dx, sigma, 0, cosmological_constant);
    basic_ccz4_rhs.rhs_equation(rhs, vars, d1, d2, advec);

    const IndexTM<int, 3> ind = {0, 0, 0};
    IntVect vect(ind);
    Coordinates<double> coords(vect, dx, {0., 0., 0.});

    ModifiedPunctureGauge modified_puncture_gauge(m_modified_ccz4_params);
    CouplingAndPotential coupling_and_potential(
        m_coupling_and_potential_params);
    double G_Newton = 1. / (16. * M_PI);
    TestField4dST<CouplingAndPotential> fdst(coupling_and_potential);
    MyModifiedGravityClass my_modified_ccz4(fdst, m_modified_ccz4_params,
                                            modified_puncture_gauge, dx, sigma,
                                            {0., 0., 0.}, G_Newton);

    // add functions a(x) and b(x) of the modified gauge
    my_modified_ccz4.add_a_and_b_rhs<double>(rhs, vars, d1, d2, advec, coords);

    // add RHS theory terms from EM Tensor
    my_modified_ccz4.add_emtensor_rhs<double>(rhs, vars, d1, d2, advec, coords);

    // add evolution of the theory fields themselves
    fdst.add_theory_rhs<double>(rhs, vars, d1, d2, advec, coords);

    // solve linear system for the theory fields that require it (e.g. 4dST)
    fdst.solve_lhs<double>(rhs, vars, d1, d2, advec, coords);

    // Compare
    double diff;
    diff = rhs.lapse - dlapsedt_known;
    if (diff > 1e-10 or diff < -1e-10)
    {
        std::cout << "RHS of lapse wrong" << std::endl;
        std::cout << "value: " << rhs.lapse << std::endl;
        std::cout << "correct value: " << dlapsedt_known << std::endl;
        std::cout << "diff: " << diff << std::endl;
        failed = -1;
    }
    FOR(i)
    {
        diff = rhs.shift[i] - dshiftdt_known[i];
        if (diff > 1e-10 or diff < -1e-10)
        {
            std::cout << "RHS of shift wrong in component [" << i << "]"
                      << std::endl;
            std::cout << "value: " << rhs.shift[i] << std::endl;
            std::cout << "correct value: " << dshiftdt_known[i] << std::endl;
            std::cout << "diff: " << diff << std::endl;
            failed = -1;
        }
    }
    FOR(i, j)
    {
        diff = rhs.h[i][j] - dhdt_known[i][j];
        if (diff > 1e-10 or diff < -1e-10)
        {
            std::cout << "RHS of h wrong in component [" << i << "][" << j
                      << "]" << std::endl;
            std::cout << "value: " << rhs.h[i][j] << std::endl;
            std::cout << "correct value: " << dhdt_known[i][j] << std::endl;
            std::cout << "diff: " << diff << std::endl;
            failed = -1;
        }
    }
    diff = rhs.chi - dchidt_known;
    if (diff > 1e-10 or diff < -1e-10)
    {
        std::cout << "RHS of chi wrong" << std::endl;
        std::cout << "value: " << rhs.chi << std::endl;
        std::cout << "correct value: " << dchidt_known << std::endl;
        std::cout << "diff: " << diff << std::endl;
        failed = -1;
    }
    diff = rhs.phi - dphidt_known;
    if (diff > 1e-10 or diff < -1e-10)
    {
        std::cout << "RHS of phi wrong" << std::endl;
        std::cout << "value: " << rhs.phi << std::endl;
        std::cout << "correct value: " << dphidt_known << std::endl;
        std::cout << "diff: " << diff << std::endl;
        failed = -1;
    }
    diff = rhs.Theta - dThetadt_known;
    if (diff > 1e-10 or diff < -1e-10)
    {
        std::cout << "RHS of Theta wrong" << std::endl;
        std::cout << "value: " << rhs.Theta << std::endl;
        std::cout << "correct value: " << dThetadt_known << std::endl;
        std::cout << "diff: " << diff << std::endl;
        failed = -1;
    }
    FOR(i)
    {
        diff = rhs.Gamma[i] - dGammadt_known[i];
        if (diff > 1e-10 or diff < -1e-10)
        {
            std::cout << "RHS of Gamma wrong in component [" << i << "]"
                      << std::endl;
            std::cout << "value: " << rhs.Gamma[i] << std::endl;
            std::cout << "correct value: " << dGammadt_known[i] << std::endl;
            std::cout << "diff: " << diff << std::endl;
            failed = -1;
        }
    }
    diff = rhs.K - dKdt_known;
    if (diff > 1e-10 or diff < -1e-10)
    {
        std::cout << "RHS of K wrong" << std::endl;
        std::cout << "value: " << rhs.K << std::endl;
        std::cout << "correct value: " << dKdt_known << std::endl;
        std::cout << "diff: " << diff << std::endl;
        failed = -1;
    }
    diff = rhs.Pi - dPidt_known;
    if (diff > 1e-10 or diff < -1e-10)
    {
        std::cout << "RHS of Pi wrong" << std::endl;
        std::cout << "value: " << rhs.Pi << std::endl;
        std::cout << "correct value: " << dPidt_known << std::endl;
        std::cout << "diff: " << diff << std::endl;
        failed = -1;
    }
    FOR(i, j)
    {
        diff = rhs.A[i][j] - dAdt_known[i][j];
        if (diff > 1e-10 or diff < -1e-10)
        {
            std::cout << "RHS of A wrong in component [" << i << "][" << j
                      << "]" << std::endl;
            std::cout << "value: " << rhs.A[i][j] << std::endl;
            std::cout << "correct value: " << dAdt_known[i][j] << std::endl;
            std::cout << "diff: " << diff << std::endl;
            failed = -1;
        }
    }
    if (!check_analytic_gb_sources(coords))
        failed = -1;

    if (failed == 0)
        std::cout << "TestField4dST test passed..." << std::endl;
    else
        std::cout << "TestField4dST test failed..." << std::endl;

    return failed;
}
