#define BOOST_TEST_MODULE legendreTest

#include <boost/test/unit_test.hpp>
#include <iomanip>
#include <random>
#include <cmath> // assoc_legendre()

#include "ut_config.h"
#include "../src/fmm_demag.h"
#include "../src/scalFMMlight/Kernels/Rotation/FRotationKernel.hpp"

/*
 *this unit test is checking the computation of associated Legendre polynom redefined in scalFMM. It
 does also check indexation in the one-D table of the P_{l,m} values, needed for Y_{l,m} Kernel
 * */

BOOST_AUTO_TEST_SUITE(ut_legendre)
BOOST_AUTO_TEST_CASE(legendre, *boost::unit_test::tolerance(10.0*UT_TOL))
    {
/**
 * std::assoc_legendre does compute the associated legendre polynom, but without the Condon-Shortley phase (-1)^m
 * see https://en.cppreference.com/w/cpp/numeric/special_functions/assoc_legendre for more infos.
 * */

    using FReal = scal_fmm::FReal;
    const int P = scal_fmm::P;
    const int SizeArray = ((P+2)*(P+1))/2;

    FReal values[SizeArray];
    FReal theta = 1.234;
    values[0] = 1.0;
    values[1] = cos(theta);
    values[2] = -sin(theta);
    FReal minusOnePow_m;

    auto at_lm = scal_fmm::KernelClass::atLm;
    scal_fmm::KernelClass::computeLegendre(values);
    for(int l=0;l<P;l++)
        {
        minusOnePow_m = 1.0;
        for(int m=0;m<=l;m++)
            {
            BOOST_TEST( values[at_lm(l,m)] == minusOnePow_m*std::assoc_legendre(l,m,cos(theta)) );
            minusOnePow_m *= -1.0;
            }
        }
    }

/** the solid harmonics computed by recurrence on (x,y,z) are compared to their definition in
 * spherical coordinates */
BOOST_AUTO_TEST_CASE(solid_harmonics, *boost::unit_test::tolerance(1e-12))
    {
    using FReal = scal_fmm::FReal;
    using Kernel = scal_fmm::KernelClass;
    const int P = scal_fmm::P;
    const int SizeArray = ((P+2)*(P+1))/2;
    const int W = Kernel::W;

    std::mt19937 gen(1);
    std::uniform_real_distribution<FReal> distrib(-1.0, 1.0);
    FReal x[W], y[W], z[W];
    for(int i=0;i<W;i++)
        {
        x[i] = distrib(gen);
        y[i] = distrib(gen);
        z[i] = distrib(gen);
        }

    FReal re[SizeArray][W], im[SizeArray][W];
    Kernel::solidHarmonics(x, y, z, re, im);

    for(int i=0;i<W;i++)
        {
        const FReal a = std::sqrt(x[i]*x[i] + y[i]*y[i] + z[i]*z[i]);
        const FReal phi = std::atan2(y[i], x[i]);
        FReal legendre[SizeArray];
        legendre[0] = 1.0;
        legendre[1] = z[i]/a;
        legendre[2] = -std::sqrt(x[i]*x[i] + y[i]*y[i])/a;
        Kernel::computeLegendre(legendre);
        for(int l=0;l<=P;l++)
            for(int m=0;m<=l;m++)
                {
                const int lm = Kernel::atLm(l,m);
                const FReal r = std::pow(a,l)/std::tgamma(l+m+1)*legendre[lm];
                // absolute errors relative to the modulus: one of the parts may be close to zero
                BOOST_TEST( 1.0 + (re[lm][i] - r*std::cos(m*(phi + M_PI_2)))/r == 1.0 );
                BOOST_TEST( 1.0 + (im[lm][i] - r*std::sin(m*(phi + M_PI_2)))/r == 1.0 );
                }
        }
    }

/** the origin is a regular point: only R_{0,0} = 1 is not zero */
BOOST_AUTO_TEST_CASE(solid_harmonics_origin)
    {
    using FReal = scal_fmm::FReal;
    using Kernel = scal_fmm::KernelClass;
    const int P = scal_fmm::P;
    const int SizeArray = ((P+2)*(P+1))/2;
    const FReal zero[Kernel::W] = {};
    FReal re[SizeArray][Kernel::W], im[SizeArray][Kernel::W];
    Kernel::solidHarmonics(zero, zero, zero, re, im);
    for(int k=0;k<SizeArray;k++)
        {
        BOOST_TEST( re[k][0] == (k == 0 ? 1.0 : 0.0) );
        BOOST_TEST( im[k][0] == 0.0 );
        }
    }
BOOST_AUTO_TEST_SUITE_END()
