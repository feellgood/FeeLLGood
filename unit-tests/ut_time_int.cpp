#define BOOST_TEST_MODULE time_integrationTest

#include <boost/test/unit_test.hpp>

#include <cstdlib>
#include <iostream>
#include <random>

#include "tetra.h"
#include "time_integration.h"
#include "ut_config.h"  // for tolerance UT_TOL macro

BOOST_AUTO_TEST_SUITE(ut_time_int)

/*-----------------------------------------------------*/
/* zero lvl tests : direct elementary member functions */
/*-----------------------------------------------------*/

BOOST_AUTO_TEST_CASE(timing_constructor, *boost::unit_test::tolerance(UT_TOL))
    {
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);

    double a = distrib(gen);
    double b = distrib(gen);

    timing prm_t = timing(1.0, std::min(a, b), std::max(a, b));

    double dt = prm_t.get_dt();

    std::cout << "test timing constructor" << std::endl;
    if (!DET_UT) std::cout << "seed =" << sd << std::endl;
    BOOST_TEST(dt == sqrt(a * b));
    }

/*---------------------------------------*/
/* second lvl tests : pure mathematics   */
/*---------------------------------------*/

BOOST_AUTO_TEST_CASE(calc_alpha_eff, *boost::unit_test::tolerance(UT_TOL))
    {
    /*
    this unit test checks the three branches of the piecewise function defining effective alpha,
    the positive one below and above M
     */
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    double alpha_LLG = distrib(gen);
    timing prm_t = timing(1e-8, 1e-14, 1e-9);

    const double dt = prm_t.get_dt();
    const double r = 0.1;
    double M = 2. * alpha_LLG * r / dt;

    Eigen::Matrix<double,Tetra::NPI,1> alpha_g;
    alpha_g.setConstant(alpha_LLG);

    // x will be a number equal to a dot product of magnetization and Heff
    std::function<double(double)> func = [M,alpha_LLG,dt](const double x)
        {
        //ref code
        double y;
        if (x > 0.)
            y = alpha_LLG + dt / 2. * x; //cases 1 and 2
        else
            {
            if (x < -M)
                y = alpha_LLG / (1. + dt / (2. * alpha_LLG) * M); //case 3
            else
                y = alpha_LLG / (1. - dt / (2. * alpha_LLG) * x); //case 4
            }
        //end ref code
        return y;
        }; // end lambda

    std::cout << "test that calc_alpha_eff gives correct effective damping parameter\n";
    if (!DET_UT) std::cout << "seed =" << sd << std::endl;
    Eigen::Matrix<double,Tetra::NPI,1> my_alpha;
    double uHeff = distrib(gen);
    Eigen::Matrix<double,Tetra::NPI,1> _uHeff;
    _uHeff.setConstant(uHeff);
    double a_eff = func(uHeff); // case 2
    my_alpha = prm_t.get_alpha_eff<Tetra::NPI>(alpha_g, _uHeff);
    for(int npi=0;npi<Tetra::NPI;npi++) { BOOST_TEST(my_alpha(npi) == a_eff); }

    uHeff *= -1.0;
    a_eff = func(uHeff); // case 4
    _uHeff.setConstant(uHeff);
    my_alpha = prm_t.get_alpha_eff<Tetra::NPI>(alpha_g, _uHeff );
    for(int npi=0;npi<Tetra::NPI;npi++) { BOOST_TEST(my_alpha(npi) == a_eff); }

    uHeff = distrib(gen) + M;
    a_eff = func(uHeff); // case 1
    _uHeff.setConstant(uHeff);
    my_alpha = prm_t.get_alpha_eff<Tetra::NPI>(alpha_g, _uHeff );
    for(int npi=0;npi<Tetra::NPI;npi++) { BOOST_TEST(my_alpha(npi) == a_eff); }

    uHeff *= -1.0;
    a_eff = func(uHeff); // case 3
    _uHeff.setConstant(uHeff);
    my_alpha = prm_t.get_alpha_eff<Tetra::NPI>(alpha_g, _uHeff );
    for(int npi=0;npi<Tetra::NPI;npi++) { BOOST_TEST(my_alpha(npi) == a_eff); }
    }

/** Relaxation of a single spin in a uniform field along z, integrated with the tangent plane scheme
 * and the effective damping of timing::get_alpha_eff, with a constant time step.
 * returns the largest error on u, compared to the analytical solution: a precession around z of
 * angle phi = H t/(1+alpha^2), and tan(theta/2) = tan(theta_0/2) exp(-alpha phi), t being the
 * reduced time */
double single_spin_error(const double alpha, const double H, const double tf, const int nbSteps)
    {
    const double dt = tf/nbSteps;
    timing prm_t = timing(tf, dt, dt);
    const Eigen::Vector3d Heff(0, 0, H);
    Eigen::Vector3d u = Eigen::Vector3d(1, 0, 1).normalized();
    const double tan_half_0 = tan(M_PI/8.);  // u is initially at 45 degrees from the field
    double error(0);

    for (int i = 1; i <= nbSteps; i++)
        {
        Eigen::Matrix<double,1,1> alpha_g(alpha);
        Eigen::Matrix<double,1,1> uHeff(u.dot(Heff));
        const double a_eff = prm_t.get_alpha_eff<1>(alpha_g, uHeff)(0);

        // v is the solution of a_eff v + u x v = H_perp in the plane orthogonal to u
        const Eigen::Vector3d H_perp = Heff - u.dot(Heff)*u;
        const Eigen::Vector3d v = (a_eff*H_perp - u.cross(H_perp))/(1. + a_eff*a_eff);
        u = (u + dt*v).normalized();

        const double phi = H*i*dt/(1. + alpha*alpha);
        const double theta = 2.*atan(tan_half_0*exp(-alpha*phi));
        const Eigen::Vector3d u_ref(sin(theta)*cos(phi), sin(theta)*sin(phi), cos(theta));
        error = std::max(error, (u - u_ref).norm());
        }
    return error;
    }

BOOST_AUTO_TEST_CASE(single_spin_relaxation)
    {
    /*
    With a low damping and a strong field, the second order correction is larger than the damping:
    the spin does not relax if this correction is bounded.
     */
    const double alpha = 0.02;
    const double H = 1./(4e-7*M_PI);      // 1 T, in A/m
    const double tf = gamma0*1e-9;        // 1 ns, in reduced time
    const double error = single_spin_error(alpha, H, tf, 2000);         // time step: 0.5 ps
    const double error_half = single_spin_error(alpha, H, tf, 4000);    // time step: 0.25 ps

    std::cout << "single spin, max error on u: " << error << ", half time step: " << error_half
              << std::endl;
    BOOST_TEST(error < 0.02);
    // second order scheme: the error is divided by 4 when the time step is halved
    BOOST_TEST(error/error_half > 3.8);
    }

BOOST_AUTO_TEST_SUITE_END()
