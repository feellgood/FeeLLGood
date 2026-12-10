#define BOOST_TEST_MODULE DMI_Test

#include <boost/test/unit_test.hpp>
#include <algorithm>
#include <random>

#include "ut_tools.h"
#include "ut_config.h"

BOOST_AUTO_TEST_SUITE(ut_DMI)

BOOST_AUTO_TEST_CASE(tet_DMI_bulk_AE)
    {
    /* structure of the contributions of DMI_bulk to matrix AE; the coefficients are sums of
     * products that cancel each other: the rounding errors are compared to the largest one */
    using namespace Nodes;
    using namespace Tetra;

    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    double a = distrib(gen);
    double b = distrib(gen);
    timing prm_t = timing(1.0, std::min(a, b), std::max(a, b));
    double DMIbulk = distrib(gen);
    double Js = distrib(gen);

    // begin code to test
    Eigen::Matrix<double, 3*N, 3*N> AE_to_check;
    AE_to_check.setZero();
    t.DMI_bulk_OffDiag(prm_t,2.0*DMIbulk/Js,AE_to_check);
    // end code to test

    //begin code ref
    double cst = prm_t.get_prefactor()*DMIbulk/Js;
    Eigen::Matrix<double, 3*N, 3*N> AE;
    AE.setZero();

    for (int npi=0;npi<NPI;npi++)
        {
        const double w = t.weight[npi];
        for(int ie = 0;ie<N; ie++)
            {
            const double dai_dx= t.da(ie,IDX_X);
            const double dai_dy= t.da(ie,IDX_Y);
            const double dai_dz= t.da(ie,IDX_Z);

            for(int je = 0;je<N; je++)
                {
                const double daj_dx= t.da(je,IDX_X);
                const double daj_dy= t.da(je,IDX_Y);
                const double daj_dz= t.da(je,IDX_Z);
                const double ai=Tetra::a[ie][npi];
                const double aj=Tetra::a[je][npi];

                AE(    ie,   N+je) -= cst*ai * -daj_dz*w;
                AE(    ie, 2*N+je) -= cst*ai *  daj_dy*w;
                AE(  N+ie,     je) -= cst*ai *  daj_dz*w;
                AE(  N+ie, 2*N+je) -= cst*ai * -daj_dx*w;
                AE(2*N+ie,     je) -= cst*ai * -daj_dy*w;
                AE(2*N+ie,   N+je) -= cst*ai *  daj_dx*w;

                AE(  N+ie,     je) -= cst*aj * -dai_dz*w;
                AE(2*N+ie,     je) -= cst*aj *  dai_dy*w;
                AE(    ie,   N+je) -= cst*aj *  dai_dz*w;
                AE(2*N+ie,   N+je) -= cst*aj * -dai_dx*w;
                AE(    ie, 2*N+je) -= cst*aj * -dai_dy*w;
                AE(  N+ie, 2*N+je) -= cst*aj *  dai_dx*w;
                }
            }
        }
    //end code ref

    const double tol = 100*UT_TOL*AE.cwiseAbs().maxCoeff();
    for (int i = 0; i < 3*N; i++)
        for (int j = 0; j < 3*N; j++)
            {
            BOOST_TEST(fabs(AE_to_check(i,j) - AE(i,j)) <= tol);
            }
    }

BOOST_AUTO_TEST_CASE(tet_DMI_bulk_BE)
	{
	// in that test we check the structure of the contributions of DMI_bulk to RHS BE
	// and the values of the coeff, not the prefactor depending on material and other params.
	// BE is a sum of terms that cancel each other: the rounding errors are compared to the
	// largest term
	using namespace Nodes;
    using namespace Tetra;

    const int nbNod = 4;
	std::vector<Nodes::Node> node;
	dummyNodes<nbNod>(node);	
	unsigned sd = my_seed();
	std::mt19937 gen(sd);
	std::uniform_real_distribution<> distrib(0.0, 1.0);
	// carefull with indices (starting from 1)
	Tetra::Tet t(node, 0, {1, 2, 3, 4});
	for (int i = 0; i < nbNod; i++)
	    { node[i].d[Nodes::CURRENT].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen)); }	

    // begin code to test
    Eigen::Matrix<double, DIM, N> BE_to_check;
    BE_to_check.setZero();
    double cst = distrib(gen); // cst should be = DMI_bulk/(mu*Ms), replaced by random number
    Eigen::Matrix<double,DIM,NPI> U;
    Eigen::Matrix<double,DIM,NPI> dUdx;
    Eigen::Matrix<double,DIM,NPI> dUdy;
    Eigen::Matrix<double,DIM,NPI> dUdz;
    t.interpolation(Nodes::get_u<CURRENT>, U, dUdx, dUdy, dUdz);
    Eigen::Matrix<double,DIM,NPI> rot_U = t.rot_U(dUdx,dUdy,dUdz);
    t.DMI_bulk_BE(cst,U,rot_U,BE_to_check);
    // end code to test

    //begin code ref
    double BE[DIM*N] = {0};
    double scale = 0;

    for (int npi=0;npi<NPI;npi++)
        {
        const double w = t.weight[npi];
        for(int ie = 0;ie<N; ie++)
            {
            const double ai = a[ie][npi];
            for (int d = 0; d < DIM; d++)
                {
                scale = std::max({scale, fabs(cst*ai*dUdx(d,npi)*w), fabs(cst*ai*dUdy(d,npi)*w),
                                  fabs(cst*ai*dUdz(d,npi)*w),
                                  fabs(cst*t.da(ie,IDX_X)*U(d,npi)*w),
                                  fabs(cst*t.da(ie,IDX_Y)*U(d,npi)*w),
                                  fabs(cst*t.da(ie,IDX_Z)*U(d,npi)*w)});
                }

            // Dbulk/Js \omega \cdot (\nabla \times u)
            BE[    ie]  += cst* ai*(dUdy(2,npi)-dUdz(1,npi)) *w;
            BE[  N+ie]  += cst* ai*(dUdz(0,npi)-dUdx(2,npi)) *w;
            BE[2*N+ie]  += cst* ai*(dUdx(1,npi)-dUdy(0,npi)) *w;

            // Dbulk/Js m \cdot (\nabla \times \omega)
            const double dai_dx = t.da(ie,IDX_X);
            const double dai_dy = t.da(ie,IDX_Y);
            const double dai_dz = t.da(ie,IDX_Z);

            BE[    ie]  += cst* (dai_dz * U(1,npi) - dai_dy * U(2,npi)) *w;
            BE[  N+ie]  += cst* (dai_dx * U(2,npi) - dai_dz * U(0,npi)) *w;
            BE[2*N+ie]  += cst* (dai_dy * U(0,npi) - dai_dx * U(1,npi)) *w;
            }
        }
    //end code ref
			
    const double tol = 100*UT_TOL*scale;
    for (int i = 0; i < DIM; i++)
        for (int j = 0; j < N; j++)
            {
            BOOST_TEST(fabs(BE_to_check(i,j) - BE[N*i+j]) <= tol);
            }
    }

BOOST_AUTO_TEST_CASE(tet_uH_DMI_bulk)
    {
    /*
    unit test on Tet::calc_uH_DMI_bulk member function
    */
    using namespace Nodes;
    using namespace Tetra;
    
    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);	
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    for (int i = 0; i < nbNod; i++)
        { node[i].d[Nodes::CURRENT].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen)); }	

    const double Dbis = distrib(gen);//DBulk/(mu0*Ms);
    Eigen::Matrix<double,DIM,NPI> U;
    Eigen::Matrix<double,DIM,NPI> dUdx;
    Eigen::Matrix<double,DIM,NPI> dUdy;
    Eigen::Matrix<double,DIM,NPI> dUdz;
    t.interpolation(Nodes::get_u<CURRENT>, U, dUdx, dUdy, dUdz);
    // begin code to test
    Eigen::Matrix<double,DIM,NPI> rot_U = t.rot_U(dUdx,dUdy,dUdz);
    Eigen::Matrix<double,NPI,1> uH_DMI_bulk = t.calc_uH_DMI_bulk(Dbis,U,rot_U);
    // end code to test

    for(int npi=0;npi<NPI;npi++)
    	{
    	// begin code ref
    	double uHDbulk = Dbis*(U(0,npi)*(dUdy(2,npi)-dUdz(1,npi)) +
        	                   U(1,npi)*(dUdz(0,npi)-dUdx(2,npi)) +
            	               U(2,npi)*(dUdx(1,npi)-dUdy(0,npi)) );
        // end code ref
        // the terms cancel each other: rounding errors compared to their absolute values
        double scale = 0;
        for (int d = 0; d < DIM; d++)
            { scale += fabs(U(d,npi))*(fabs(dUdx(d,npi)) + fabs(dUdy(d,npi)) + fabs(dUdz(d,npi))); }
        scale *= Dbis;
        BOOST_TEST(fabs(uH_DMI_bulk(npi) - uHDbulk) <= 100*UT_TOL*scale);
    	}
    }
BOOST_AUTO_TEST_CASE(tet_DMI_interf_AE)
    {
    /* structure of the contributions of the interfacial DMI to matrix AE, for an interface
     * normal along z: the formula with in-plane derivatives only; the coefficients
     * are differences of products: the rounding errors are compared to the largest one */
    using namespace Nodes;
    using namespace Tetra;

    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    double a = distrib(gen);
    double b = distrib(gen);
    timing prm_t = timing(1.0, std::min(a, b), std::max(a, b));
    double D = distrib(gen);
    double Js = distrib(gen);

    // begin code to test
    Eigen::Matrix<double, 3*N, 3*N> AE_to_check;
    AE_to_check.setZero();
    t.DMI_interf_OffDiag(prm_t, 2.0*D/Js, Eigen::Vector3d::UnitZ(), AE_to_check);
    // end code to test

    //begin code ref
    double cst = prm_t.get_prefactor()*D/Js;
    Eigen::Matrix<double, 3*N, 3*N> AE;
    AE.setZero();

    for (int npi=0;npi<NPI;npi++)
        {
        const double w = t.weight[npi];
        for(int ie = 0;ie<N; ie++)
            {
            const double dai_dx = t.da(ie,IDX_X);
            const double dai_dy = t.da(ie,IDX_Y);
            const double ai = Tetra::a[ie][npi];
            for(int je = 0;je<N; je++)
                {
                const double daj_dx = t.da(je,IDX_X);
                const double daj_dy = t.da(je,IDX_Y);
                const double aj = Tetra::a[je][npi];

                AE(    ie, 2*N+je) += cst*ai *  daj_dx*w;
                AE(  N+ie, 2*N+je) += cst*ai *  daj_dy*w;
                AE(2*N+ie,     je) += cst*ai * -daj_dx*w;
                AE(2*N+ie,   N+je) += cst*ai * -daj_dy*w;

                AE(    ie, 2*N+je) += cst*aj * -dai_dx*w;
                AE(  N+ie, 2*N+je) += cst*aj * -dai_dy*w;
                AE(2*N+ie,     je) += cst*aj *  dai_dx*w;
                AE(2*N+ie,   N+je) += cst*aj *  dai_dy*w;
                }
            }
        }
    //end code ref

    const double tol = 100*UT_TOL*AE.cwiseAbs().maxCoeff();
    for (int i = 0; i < 3*N; i++)
        for (int j = 0; j < 3*N; j++)
            {
            BOOST_TEST(fabs(AE_to_check(i,j) - AE(i,j)) <= tol);
            }
    }

BOOST_AUTO_TEST_CASE(tet_DMI_interf_BE)
    {
    /* contributions of the interfacial DMI to RHS BE, for an interface normal along z: the
     * formula with in-plane derivatives only. Since BE is linear in u and AE is
     * -prefactor dBE/du, the test also checks that BE = -AE u/prefactor. BE is a sum of
     * terms that cancel each other: the rounding errors are compared to the largest term */
    using namespace Nodes;
    using namespace Tetra;

    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    for (int i = 0; i < nbNod; i++)
        { node[i].d[Nodes::CURRENT].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen)); }

    // begin code to test
    Eigen::Matrix<double, DIM, N> BE_to_check;
    BE_to_check.setZero();
    double cst = distrib(gen); // cst should be = DMI_interf/(mu0*Ms), replaced by random number
    Eigen::Matrix<double,DIM,NPI> U;
    Eigen::Matrix<double,DIM,NPI> dUdx;
    Eigen::Matrix<double,DIM,NPI> dUdy;
    Eigen::Matrix<double,DIM,NPI> dUdz;
    t.interpolation(Nodes::get_u<CURRENT>, U, dUdx, dUdy, dUdz);
    t.DMI_interf_BE(cst, Eigen::Vector3d::UnitZ(), U, dUdx, dUdy, dUdz, BE_to_check);
    // end code to test

    //begin code ref
    double BE[DIM*N] = {0};
    double scale = 0;

    for (int npi=0;npi<NPI;npi++)
        {
        const double w = t.weight[npi];
        for(int ie = 0;ie<N; ie++)
            {
            const double ai = a[ie][npi];
            const double dai_dx = t.da(ie,IDX_X);
            const double dai_dy = t.da(ie,IDX_Y);

            // D/Js (w_z div(u) - w.grad(u_z))
            BE[    ie] += -cst* ai*dUdx(2,npi) *w;
            BE[  N+ie] += -cst* ai*dUdy(2,npi) *w;
            BE[2*N+ie] += +cst* ai*(dUdx(0,npi)+dUdy(1,npi)) *w;
            // -D/Js (u.grad(w_z) - u_z div(w))
            BE[    ie] += +cst* dai_dx*U(2,npi) *w;
            BE[  N+ie] += +cst* dai_dy*U(2,npi) *w;
            BE[2*N+ie] += -cst* (dai_dx*U(0,npi) + dai_dy*U(1,npi)) *w;

            // the general code also computes a_i d_z u_z and u_z d_z a_i, which cancel out
            const double dai_dz = t.da(ie,IDX_Z);
            scale = std::max({scale, fabs(cst*ai*dUdx(2,npi)*w), fabs(cst*ai*dUdy(2,npi)*w),
                              fabs(cst*ai*dUdx(0,npi)*w), fabs(cst*ai*dUdy(1,npi)*w),
                              fabs(cst*dai_dx*U(2,npi)*w), fabs(cst*dai_dy*U(2,npi)*w),
                              fabs(cst*dai_dx*U(0,npi)*w), fabs(cst*dai_dy*U(1,npi)*w),
                              fabs(cst*ai*dUdz(2,npi)*w), fabs(cst*dai_dz*U(2,npi)*w)});
            }
        }
    //end code ref

    timing prm_t = timing(1.0, 0.1, 0.5);
    Eigen::Matrix<double, 3*N, 3*N> AE;
    AE.setZero();
    t.DMI_interf_OffDiag(prm_t, 2.0*cst, Eigen::Vector3d::UnitZ(), AE);
    Eigen::Matrix<double, 3*N, 1> u_nod;
    for (int j = 0; j < N; j++)
        for (int d = 0; d < DIM; d++)
            { u_nod(d*N+j) = node[j].d[Nodes::CURRENT].u[d]; }
    Eigen::Matrix<double, 3*N, 1> AE_u = -AE*u_nod/prm_t.get_prefactor();

    const double tol = 100*UT_TOL*scale;
    for (int i = 0; i < DIM; i++)
        for (int j = 0; j < N; j++)
            {
            BOOST_TEST(fabs(BE_to_check(i,j) - BE[N*i+j]) <= tol);
            BOOST_TEST(fabs(BE_to_check(i,j) - AE_u(N*i+j)) <= tol);
            }
    }

BOOST_AUTO_TEST_CASE(tet_uH_DMI_interf)
    {
    /*
    unit test on Tet::calc_uH_DMI_interf member function, for an interface normal along z:
    the formula with in-plane derivatives only
    */
    using namespace Nodes;
    using namespace Tetra;

    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    for (int i = 0; i < nbNod; i++)
        { node[i].d[Nodes::CURRENT].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen)); }

    const double Dbis = distrib(gen); // 2 DMI_interf/(mu0*Ms)
    Eigen::Matrix<double,DIM,NPI> U;
    Eigen::Matrix<double,DIM,NPI> dUdx;
    Eigen::Matrix<double,DIM,NPI> dUdy;
    Eigen::Matrix<double,DIM,NPI> dUdz;
    t.interpolation(Nodes::get_u<CURRENT>, U, dUdx, dUdy, dUdz);
    // begin code to test
    Eigen::Matrix<double,NPI,1> uH =
            t.calc_uH_DMI_interf(Dbis, Eigen::Vector3d::UnitZ(), U, dUdx, dUdy, dUdz);
    // end code to test

    for(int npi=0;npi<NPI;npi++)
        {
        // begin code ref
        double uH_ref = Dbis*(-U(0,npi)*dUdx(2,npi) - U(1,npi)*dUdy(2,npi)
                              + U(2,npi)*(dUdx(0,npi) + dUdy(1,npi)));
        // end code ref
        // the terms cancel each other: rounding errors compared to their absolute values
        // the general code also computes u_z d_z u_z twice, with opposite signs
        double scale = Dbis*(fabs(U(0,npi)*dUdx(2,npi)) + fabs(U(1,npi)*dUdy(2,npi))
                             + fabs(U(2,npi)*(dUdx(0,npi) + dUdy(1,npi)))
                             + 2*fabs(U(2,npi)*dUdz(2,npi)));
        BOOST_TEST(fabs(uH(npi) - uH_ref) <= 100*UT_TOL*scale);
        }
    }
BOOST_AUTO_TEST_CASE(tet_DMI_interf_normal_AE)
    {
    /* contributions of the interfacial DMI to matrix AE for a random interface normal n,
     * against the component formula of -prefactor dBE/du:
     * AE(cN+k, dN+l) = prefactor D/Js w (a_k da_l,c n_d + n_c a_l da_k,d - a_k n_c da_l,d
     *                                    - a_l n_d da_k,c) */
    using namespace Nodes;
    using namespace Tetra;

    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    double a = distrib(gen);
    double b = distrib(gen);
    timing prm_t = timing(1.0, std::min(a, b), std::max(a, b));
    double D = distrib(gen);
    double Js = distrib(gen);
    const Eigen::Vector3d n = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));

    // begin code to test
    Eigen::Matrix<double, 3*N, 3*N> AE_to_check;
    AE_to_check.setZero();
    t.DMI_interf_OffDiag(prm_t, 2.0*D/Js, n, AE_to_check);
    // end code to test

    //begin code ref
    double cst = prm_t.get_prefactor()*D/Js;
    Eigen::Matrix<double, 3*N, 3*N> AE;
    AE.setZero();
    for (int npi=0;npi<NPI;npi++)
        {
        const double w = t.weight[npi];
        for(int k = 0;k<N; k++)
            for(int l = 0;l<N; l++)
                {
                const double ak = Tetra::a[k][npi];
                const double al = Tetra::a[l][npi];
                for (int c = 0; c < DIM; c++)
                    for (int d = 0; d < DIM; d++)
                        {
                        AE(c*N+k, d*N+l) += cst*w*( ak*t.da(l,c)*n(d) + n(c)*al*t.da(k,d)
                                                  - ak*n(c)*t.da(l,d) - al*n(d)*t.da(k,c) );
                        }
                }
        }
    //end code ref

    const double tol = 100*UT_TOL*AE.cwiseAbs().maxCoeff();
    for (int i = 0; i < 3*N; i++)
        for (int j = 0; j < 3*N; j++)
            {
            BOOST_TEST(fabs(AE_to_check(i,j) - AE(i,j)) <= tol);
            }
    }

BOOST_AUTO_TEST_CASE(tet_DMI_interf_normal_BE)
    {
    /* contributions of the interfacial DMI to RHS BE for a random interface normal n, against
     * the component formula of -1/Js dE/du, E = int D n_j (u_i d_i u_j - u_j d_i u_i):
     * BE(c,k) = D/Js w (-a_k n_j d_c u_j - n_c u_i da_k,i + a_k n_c d_i u_i + u_j n_j da_k,c),
     * and the consistency BE = -AE u/prefactor */
    using namespace Nodes;
    using namespace Tetra;

    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    for (int i = 0; i < nbNod; i++)
        { node[i].d[Nodes::CURRENT].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen)); }
    const Eigen::Vector3d n = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));

    // begin code to test
    Eigen::Matrix<double, DIM, N> BE_to_check;
    BE_to_check.setZero();
    double cst = distrib(gen); // cst should be = DMI_interf/(mu0*Ms), replaced by random number
    Eigen::Matrix<double,DIM,NPI> U, dUdx, dUdy, dUdz;
    t.interpolation(Nodes::get_u<CURRENT>, U, dUdx, dUdy, dUdz);
    t.DMI_interf_BE(cst, n, U, dUdx, dUdy, dUdz, BE_to_check);
    // end code to test

    //begin code ref
    // (*dU[i])(j,npi) = d_i u_j
    const Eigen::Matrix<double,DIM,NPI> *dU[DIM] = {&dUdx, &dUdy, &dUdz};
    double BE[DIM*N] = {0};
    double scale = 0;
    for (int npi=0;npi<NPI;npi++)
        {
        const double w = t.weight[npi];
        for(int k = 0;k<N; k++)
            {
            const double ak = a[k][npi];
            for (int c = 0; c < DIM; c++)
                {
                double val = 0, absval = 0;
                for (int i = 0; i < DIM; i++)
                    {
                    const double terms[4] = { -ak*n(i)*(*dU[c])(i,npi), -n(c)*U(i,npi)*t.da(k,i),
                                              ak*n(c)*(*dU[i])(i,npi), U(i,npi)*n(i)*t.da(k,c) };
                    for (double x : terms)
                        { val += x; absval += fabs(x); }
                    }
                BE[c*N+k] += cst*w*val;
                scale = std::max(scale, cst*fabs(w)*absval); // w < 0 for one Gauss point
                }
            }
        }
    //end code ref

    timing prm_t = timing(1.0, 0.1, 0.5);
    Eigen::Matrix<double, 3*N, 3*N> AE;
    AE.setZero();
    t.DMI_interf_OffDiag(prm_t, 2.0*cst, n, AE);
    Eigen::Matrix<double, 3*N, 1> u_nod;
    for (int j = 0; j < N; j++)
        for (int d = 0; d < DIM; d++)
            { u_nod(d*N+j) = node[j].d[Nodes::CURRENT].u[d]; }
    Eigen::Matrix<double, 3*N, 1> AE_u = -AE*u_nod/prm_t.get_prefactor();

    const double tol = 100*UT_TOL*scale;
    for (int i = 0; i < DIM; i++)
        for (int j = 0; j < N; j++)
            {
            BOOST_TEST(fabs(BE_to_check(i,j) - BE[N*i+j]) <= tol);
            BOOST_TEST(fabs(BE_to_check(i,j) - AE_u(N*i+j)) <= tol);
            }
    }

BOOST_AUTO_TEST_CASE(tet_uH_DMI_interf_normal)
    {
    /* Tet::calc_uH_DMI_interf for a random interface normal n, against the component formula
     * Dbis n_j (u_j d_i u_i - u_i d_i u_j) */
    using namespace Nodes;
    using namespace Tetra;

    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    for (int i = 0; i < nbNod; i++)
        { node[i].d[Nodes::CURRENT].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen)); }
    const Eigen::Vector3d n = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));

    const double Dbis = distrib(gen); // 2 DMI_interf/(mu0*Ms)
    Eigen::Matrix<double,DIM,NPI> U, dUdx, dUdy, dUdz;
    t.interpolation(Nodes::get_u<CURRENT>, U, dUdx, dUdy, dUdz);
    // begin code to test
    Eigen::Matrix<double,NPI,1> uH = t.calc_uH_DMI_interf(Dbis, n, U, dUdx, dUdy, dUdz);
    // end code to test

    // (*dU[i])(j,npi) = d_i u_j
    const Eigen::Matrix<double,DIM,NPI> *dU[DIM] = {&dUdx, &dUdy, &dUdz};
    for(int npi=0;npi<NPI;npi++)
        {
        // begin code ref
        double uH_ref = 0, scale = 0;
        for (int i = 0; i < DIM; i++)
            for (int j = 0; j < DIM; j++)
                {
                const double t1 = n(j)*U(j,npi)*(*dU[i])(i,npi);
                const double t2 = -n(j)*U(i,npi)*(*dU[i])(j,npi);
                uH_ref += Dbis*(t1 + t2);
                scale += Dbis*(fabs(t1) + fabs(t2));
                }
        // end code ref
        BOOST_TEST(fabs(uH(npi) - uH_ref) <= 100*UT_TOL*scale);
        }
    }

BOOST_AUTO_TEST_CASE(tet_DMI_interf_rotation)
    {
    /* the interfacial DMI is invariant under a rotation R applied together to the tetrahedron,
     * the magnetization and the normal: the energy is unchanged and the right hand side BE
     * is rotated. For n = e_z the energy does not depend on the z derivatives, so this also
     * checks that the general formula reproduces the in-plane one in the rotated frame. */
    using namespace Nodes;
    using namespace Tetra;

    const int nbNod = 4;
    std::vector<Nodes::Node> node, node_rot;
    dummyNodes<nbNod>(node);
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);

    const Eigen::Vector3d axis = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));
    const Eigen::Matrix3d R = Eigen::AngleAxisd(2 * M_PI * distrib(gen), axis).toRotationMatrix();
    const Eigen::Vector3d n = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));
    for (int i = 0; i < nbNod; i++)
        { node[i].d[Nodes::NEXT].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen)); }
    node_rot = node;
    for (int i = 0; i < nbNod; i++)
        {
        node_rot[i].p = R*node[i].p;
        node_rot[i].d[Nodes::NEXT].u = R*node[i].d[Nodes::NEXT].u;
        }
    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    Tetra::Tet t_rot(node_rot, 0, {1, 2, 3, 4});

    Tetra::prm param, param_rot;
    param.DMI_interf = distrib(gen);
    param.DMI_interf_n = n;
    param_rot.DMI_interf = param.DMI_interf;
    param_rot.DMI_interf_n = R*n;

    Eigen::Matrix<double,DIM,NPI> u, dudx, dudy, dudz;
    t.interpolation(Nodes::get_u<NEXT>, u, dudx, dudy, dudz);
    Eigen::Matrix<double,DIM,NPI> ur, durdx, durdy, durdz;
    t_rot.interpolation(Nodes::get_u<NEXT>, ur, durdx, durdy, durdz);

    const double E = t.DMIInterfEnergy(param, u, dudx, dudy, dudz);
    const double E_rot = t_rot.DMIInterfEnergy(param_rot, ur, durdx, durdy, durdz);

    Eigen::Matrix<double,DIM,N> BE, BE_rot;
    BE.setZero();
    BE_rot.setZero();
    t.DMI_interf_BE(param.DMI_interf, n, u, dudx, dudy, dudz, BE);
    t_rot.DMI_interf_BE(param.DMI_interf, R*n, ur, durdx, durdy, durdz, BE_rot);

    // scale of the terms that cancel each other
    const double scale = param.DMI_interf*(u.cwiseAbs().maxCoeff())
                         *(dudx.cwiseAbs().maxCoeff() + dudy.cwiseAbs().maxCoeff()
                           + dudz.cwiseAbs().maxCoeff())*t.weight.sum();
    BOOST_TEST(fabs(E - E_rot) <= 1000*UT_TOL*scale);
    const double tol = 1000*UT_TOL*BE.cwiseAbs().maxCoeff();
    for (int i = 0; i < N; i++)
        for (int d = 0; d < DIM; d++)
            { BOOST_TEST(fabs((R*BE.col(i))(d) - BE_rot(d, i)) <= tol); }
    }
BOOST_AUTO_TEST_SUITE_END()
