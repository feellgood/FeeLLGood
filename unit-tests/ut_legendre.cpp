#define BOOST_TEST_MODULE legendreTest

#include <boost/test/unit_test.hpp>
#include <iomanip>
#include <random>
#include <cmath> // assoc_legendre()
#include <vector>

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
 * spherical coordinates. The error is relative to the maximum of |R_{l,m}| on the sphere of the
 * point: relative to |R_{l,m}| itself, it would be meaningless where R_{l,m} vanishes. The points
 * are random, a quarter of them close to the plane z = 0 and a quarter close to the z axis, where
 * the spherical coordinates are singular or ill-conditioned, plus a regular grid in (theta, phi)
 * that contains the poles, the equator and the planes x = 0 and y = 0, at three radii. */
BOOST_AUTO_TEST_CASE(solid_harmonics)
    {
    using FReal = scal_fmm::FReal;
    using Kernel = scal_fmm::KernelClass;
    const int P = scal_fmm::P;
    const int SizeArray = ((P+2)*(P+1))/2;
    const int W = Kernel::W;
    const double tol = 1e-13;

    // maximum over theta of |P_{l,m}(cos theta)|/(l+m)!, i.e. of |R_{l,m}| on the unit sphere
    std::vector<double> scale(SizeArray, 0.0);
    const int nbTheta = 10000;
    for(int k=0;k<=nbTheta;k++)
        {
        const FReal theta = M_PI*k/nbTheta;
        FReal legendre[SizeArray];
        legendre[0] = 1.0;
        legendre[1] = std::cos(theta);
        legendre[2] = -std::sin(theta);
        Kernel::computeLegendre(legendre);
        for(int l=0;l<=P;l++)
            for(int m=0;m<=l;m++)
                {
                const int lm = Kernel::atLm(l,m);
                scale[lm] = std::max(scale[lm], std::abs(double(legendre[lm]))/std::tgamma(l+m+1));
                }
        }

    std::vector<double> inv_factorial(2*P+1);  // 1/n!
    for(int n=0;n<=2*P;n++)
        { inv_factorial[n] = 1.0/std::tgamma(n+1); }
    std::vector<double> max_error(P+1, 0.0);
    long nbPoints = 0;
    // computes the harmonics of W points and updates the maximal errors
    auto check = [&](const FReal (&x)[W], const FReal (&y)[W], const FReal (&z)[W])
        {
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
            double cos_m[P+1], sin_m[P+1];
            for(int m=0;m<=P;m++)
                {
                cos_m[m] = std::cos(m*(phi + M_PI_2));
                sin_m[m] = std::sin(m*(phi + M_PI_2));
                }
            double a_l = 1.0; // a^l
            for(int l=0;l<=P;l++)
                {
                for(int m=0;m<=l;m++)
                    {
                    const int lm = Kernel::atLm(l,m);
                    const double r = a_l*inv_factorial[l+m]*legendre[lm];
                    const double dre = re[lm][i] - r*cos_m[m], dim = im[lm][i] - r*sin_m[m];
                    const double error = std::sqrt(dre*dre + dim*dim);
                    max_error[l] = std::max(max_error[l], error/(a_l*scale[lm]));
                    }
                a_l *= a;
                }
            }
        nbPoints += W;
        };

    // random points
    std::mt19937 gen(1);
    std::uniform_real_distribution<FReal> distrib(-1.0, 1.0);
    const int nbBlocks = 31250;  // 250000 random points
    for(int block=0;block<nbBlocks;block++)
        {
        FReal x[W], y[W], z[W];
        for(int i=0;i<W;i++)
            {
            x[i] = distrib(gen);
            y[i] = distrib(gen);
            z[i] = distrib(gen);
            if (block % 4 == 1)
                { z[i] *= 1e-6; } // close to the plane z = 0
            else if (block % 4 == 2)
                { x[i] *= 1e-6; y[i] *= 1e-6; } // close to the z axis
            }
        check(x, y, z);
        }

    // regular grid: theta = k pi/180, phi = j pi/180, at three radii
    const int nbPhi = 360;
    static_assert(nbPhi % W == 0);
    for(const FReal radius : {FReal(1e-3), FReal(0.5), FReal(1.7)})
        for(int k=0;k<=180;k++)
            for(int j0=0;j0<nbPhi;j0+=W)
                {
                FReal x[W], y[W], z[W];
                for(int i=0;i<W;i++)
                    {
                    const FReal theta = M_PI*k/180, phi = 2*M_PI*(j0+i)/nbPhi;
                    // exact values on the axes and the planes of symmetry
                    const FReal st = (k == 0 || k == 180) ? 0 : std::sin(theta);
                    const FReal ct = (k == 90) ? 0 : std::cos(theta);
                    const FReal sp = ((j0+i) % 180 == 0) ? 0 : std::sin(phi);
                    const FReal cp = ((j0+i) % 180 == 90) ? 0 : std::cos(phi);
                    x[i] = radius*st*cp;
                    y[i] = radius*st*sp;
                    z[i] = radius*ct;
                    }
                check(x, y, z);
                }

    std::cout << "solid harmonics, " << nbPoints << " points, maximal error relative to the "
              << "maximum of |R_{l,m}| on the sphere:\n";
    for(int l=0;l<=P;l++)
        {
        std::cout << "  l = " << l << ": " << max_error[l] << std::endl;
        BOOST_TEST(max_error[l] < tol);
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
