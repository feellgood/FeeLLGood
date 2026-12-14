#define BOOST_TEST_MODULE tetraTest

#include <boost/test/unit_test.hpp>
#include <iomanip>
#include <random>

#include "tetra.h"
#include "triangle.h"
#include "tiny.h"
#include "ut_tools.h"
#include "ut_config.h"

BOOST_AUTO_TEST_SUITE(ut_energy)

/*
 *test of the second order uniaxial anisotropy energy expression
 * */
BOOST_AUTO_TEST_CASE(uniaxialAnisotropyEnergy, *boost::unit_test::tolerance(UT_TOL))
    {
    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);

    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);

    for (int i = 0; i < nbNod; i++)
        {
        node[i].d[0].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));
        }

    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    double u_nod[Nodes::DIM][Tetra::N];
    for (int ie=0;ie < Tetra::N; ie++)
        {
        int i = t.ind[ie];
        Nodes::dataNode &d0 = node[i].d[0];
        for (int dim=0;dim<Nodes::DIM;dim++)
            { u_nod[dim][ie] = d0.u(dim); }
        }

    Tetra::prm param;
    param.K = distrib(gen);
    param.uk = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));
    Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> U;
    double u[Nodes::DIM][Tetra::NPI];
    tiny::mult<double, 3, Tetra::N, Tetra::NPI>(u_nod, Tetra::a, u);

    for (int npi=0; npi < Tetra::NPI; npi++)
        {
        U.col(npi) << u[Nodes::IDX_X][npi], u[Nodes::IDX_Y][npi], u[Nodes::IDX_Z][npi];
        }
    double energyToTest = t.uniaxialAnisotropyEnergy(param,U);
    // begin code ref from src_Tube_scalfmm_zhang_ec_mu_oersted_spinHall_thiele_dyn20260203_dev
    // file MuMag_energy.cc
    double dens[Tetra::NPI];
    double uk00=param.uk(Nodes::IDX_X);
    double uk01=param.uk(Nodes::IDX_Y);
    double uk02=param.uk(Nodes::IDX_Z);
    for (int npi=0;npi<Tetra::NPI;npi++)
        {
        double al0 = uk00*u[0][npi] + uk01*u[1][npi] + uk02*u[2][npi];
        dens[npi] = -param.K*sq(al0);
        }
    double energyRef(0);
    for(int npi=0;npi<Tetra::NPI;npi++)
        { energyRef += t.weight[npi] * dens[npi]; }
    //end code ref
    BOOST_TEST( energyToTest == energyRef);
    }

/*---------------------------------------*/
/* test: check if demag energy computed through demag field Hd gives same energy as tet+tri demag energy computed from scaler potential phi   */
/*---------------------------------------*/

BOOST_AUTO_TEST_CASE(demagEnergy, *boost::unit_test::tolerance(UT_TOL))
    {
    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);

    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);

    for (int i = 0; i < nbNod; i++)
        {
        node[i].d[1].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));
        node[i].d[1].phi = distrib(gen);
        }

    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});

    double t_dadx[Tetra::N][Tetra::NPI],t_dady[Tetra::N][Tetra::NPI],t_dadz[Tetra::N][Tetra::NPI];
    
    for(int i=0;i<Tetra::N;i++)
        for(int j=0;j<Tetra::NPI;j++)
            {
            t_dadx[i][j] = t.da(i,0);//t.dadx(i,j);
            t_dady[i][j] = t.da(i,1);//t.dady(i,j);
            t_dadz[i][j] = t.da(i,2);//t.dadz(i,j);
            }
    // ref code (with minimal adaptations of MuMag::energy method in file MuMag_energy.cc of
    // src_Tube_scalfmm_thiaville_ec_mu_oersted_thiele_dyn20180903.tgz )

    double Ms = distrib(gen);
    double u_nod[3][Tetra::N], u[3][Tetra::NPI];
    double negphi_nod[Tetra::N], Hdx[Tetra::NPI], Hdy[Tetra::NPI], Hdz[Tetra::NPI];
    
    for (int ie=0; ie<Tetra::N; ie++)
        {
        int i= t.ind[ie];
        for (int dim=0; dim<3; dim++)
            { u_nod[dim][ie] = node[i].d[1].u[dim]; }
        negphi_nod[ie] = -node[i].d[1].phi;
        }
    
    tiny::mult<double, 3, Tetra::N, Tetra::NPI> (u_nod, Tetra::a, u);
    tiny::transposed_mult<double, Tetra::N, Tetra::NPI> (negphi_nod, t_dadx, Hdx);
	tiny::transposed_mult<double, Tetra::N, Tetra::NPI> (negphi_nod, t_dady, Hdy);
	tiny::transposed_mult<double, Tetra::N, Tetra::NPI> (negphi_nod, t_dadz, Hdz);
    
    double dens[Tetra::NPI];
    for (int npi=0; npi<Tetra::NPI; npi++) {
        dens[npi] = -0.5*mu0*Ms* (u[0][npi]*Hdx[npi] + u[1][npi]*Hdy[npi] + u[2][npi]*Hdz[npi]);
        }
    double Edemag(0);
    for (int npi=0; npi<Tetra::NPI; npi++) { Edemag += dens[npi]*t.weight[npi]; }
    // end ref code
    
    //code to test
    Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> _u,dudx,dudy,dudz;
    Eigen::Matrix<double,Tetra::NPI,1> _phi;
    t.interpolation(Nodes::get_u<Nodes::NEXT>, _u, dudx, dudy, dudz);
    t.interpolation(Nodes::get_phi<Nodes::NEXT>, _phi);
    Tetra::prm param;
    param.Ms = Ms;
    double result_to_test = t.demagEnergy(param, dudx, dudy, dudz, _phi);
    std::cout << "E_demag(vol)= " << result_to_test << std::endl;
    
    const int ia = t.ind[0] + 1;
    const int ib = t.ind[1] + 1;
    const int ic = t.ind[2] + 1;
    const int id = t.ind[3] + 1;
    
    std::vector<Triangle::Tri> fa;
    fa.push_back( Triangle::Tri(node, 0, {ia, ic, ib} ));
    fa.push_back( Triangle::Tri(node, 0, {ib, ic, id} ));
    fa.push_back( Triangle::Tri(node, 0, {ia, id, ic} ));
    fa.push_back( Triangle::Tri(node, 0, {ia, ib, id} ));
    std::for_each(fa.begin(),fa.end(),[Ms](Triangle::Tri &f){ f.dMs = Ms;});
    
    std::for_each(fa.begin(),fa.end(), [&result_to_test](Triangle::Tri &f)
        {
        Eigen::Matrix<double,Triangle::NPI,1> phi_fa;
        Eigen::Matrix<double,Nodes::DIM,Triangle::NPI> u_fa;
        f.interpolation(Nodes::get_u<Nodes::NEXT>, u_fa);
        f.interpolation(Nodes::get_phi<Nodes::NEXT>, phi_fa);
        result_to_test += f.demagEnergy(u_fa, phi_fa);
        });
    // end code to test
    std::cout << "val ref Edemag= " << std::setprecision(15) << Edemag << std::endl;
    std::cout << "val to test Edemag= " << result_to_test << std::endl;
    BOOST_TEST( Nodes::sq(result_to_test - Edemag) == 0.0 );
    }

BOOST_AUTO_TEST_CASE(zeemanEnergyWithVarField, *boost::unit_test::tolerance(UT_TOL))
    {
    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);

    Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> Hext;
    Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> u;
    for(int i=0;i<Nodes::DIM;i++)
        for(int j=0;j<Tetra::NPI;j++)
            {
            Hext(i,j) = distrib(gen);
            u(i,j) = distrib(gen);
            }

    // dens is the result to test
    Eigen::Matrix<double,Tetra::NPI,1> dens = u.cwiseProduct(Hext).colwise().sum();

    for(int i = 0;i<Tetra::NPI;i++)
        {
        double p_scal=Hext.col(i).dot(u.col(i));

        BOOST_TEST( dens[i] == p_scal );
        }
    }

/** test of the math expression of the DMI bulk contribution to energy
 * It does test the whole algebra and the sign, including DMI constant
 * */
BOOST_AUTO_TEST_CASE(DMIBulkEnergy)
	{
	using namespace Nodes;
	const int nbNod = 4;
	std::vector<Nodes::Node> node;
	dummyNodes<nbNod>(node);

	unsigned sd = my_seed();
	std::mt19937 gen(sd);
	std::uniform_real_distribution<> distrib(0.0, 1.0);

	for (int i = 0; i < nbNod; i++)
	    { node[i].d[1].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen)); }

	// carefull with indices (starting from 1)
	Tetra::Tet t(node, 0, {1, 2, 3, 4});
    Tetra::prm param;
    param.DMI = distrib(gen);

    Eigen::Matrix<double,DIM,Tetra::NPI> u;
	Eigen::Matrix<double,DIM,Tetra::NPI> dudx;
	Eigen::Matrix<double,DIM,Tetra::NPI> dudy;
	Eigen::Matrix<double,DIM,Tetra::NPI> dudz;
	t.interpolation(Nodes::get_u<Nodes::NEXT>, u, dudx, dudy, dudz);
   	// begin code to test
	Eigen::Matrix<double,Tetra::NPI,1> dens;
    Eigen::Matrix<double,DIM,Tetra::NPI> tmp = t.rot_U(dudx,dudy,dudz);	
    for (int npi = 0; npi < Tetra::NPI; npi++)
	    {
        dens[npi] = u.col(npi).dot(tmp.col(npi));
        dens[npi] *= t.weight[npi];
        }
	dens *= param.DMI;
    
    double val_to_test = t.DMIBulkEnergy(param,u,tmp);
    // end code to test

    // the terms of the density cancel each other: rounding errors are compared to the sum of
    // their absolute values
    double E_scale = 0;
    for(int npi = 0;npi<Tetra::NPI;npi++)
	    {
	    double tmp_npi = param.DMI*t.weight[npi]*(u(0,npi)*(dudy(2,npi)-dudz(1,npi)) +
	                                              u(1,npi)*(dudz(0,npi)-dudx(2,npi)) +
	                                              u(2,npi)*(dudx(1,npi)-dudy(0,npi)) );
        double scale = 0;
        for (int d = 0; d < DIM; d++)
            { scale += fabs(u(d,npi))*(fabs(dudx(d,npi)) + fabs(dudy(d,npi)) + fabs(dudz(d,npi))); }
        scale *= param.DMI*fabs(t.weight[npi]); // the 5-point rule has a negative weight
        E_scale += scale;
        BOOST_TEST(fabs(dens[npi] - tmp_npi) <= 100*UT_TOL*scale);
	    }
	BOOST_TEST(fabs(dens.sum() - val_to_test) <= 100*UT_TOL*E_scale);
    }

/** sign of the bulk DMI, on a helix u = (0, cos(x), sin(x)): u.rot(u) = -1, hence a negative
 * energy for DMI > 0. The test uses the P1 interpolation of the helix on the reference tetrahedron.
 * */
BOOST_AUTO_TEST_CASE(DMIBulk_sign)
    {
    using namespace Nodes;
    std::vector<Nodes::Node> node;
    dummyNodes<4>(node);
    for (Nodes::Node &n : node)
        { n.d[NEXT].u = Eigen::Vector3d(0, cos(n.p.x()), sin(n.p.x())); }

    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    Tetra::prm param;
    param.DMI = 1.0;

    Eigen::Matrix<double,DIM,Tetra::NPI> u, dudx, dudy, dudz;
    t.interpolation(Nodes::get_u<NEXT>, u, dudx, dudy, dudz);
    Eigen::Matrix<double,DIM,Tetra::NPI> rot_u = t.rot_U(dudx, dudy, dudz);
    BOOST_TEST(t.DMIBulkEnergy(param, u, rot_u) < 0);
    }

/** consistency of the bulk DMI energy with the right hand side Lp built by Tet::integrales: the
 * contribution of the DMI to Lp is -1/(mu0 Ms) dE/du, projected on the tangent basis (ep, eq) of
 * each node. E is a quadratic form of the nodal magnetization, its centered difference is exact.
 * */
BOOST_AUTO_TEST_CASE(DMIBulk_integrales)
    {
    using namespace Nodes;
    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);

    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);

    for (Nodes::Node &n : node)
        {
        n.d[CURRENT].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));
        n.setBasis(2 * M_PI * distrib(gen));
        }

    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    Tetra::prm param;
    param.alpha_LLG = 0.5;
    param.A = 1.0;
    param.Ms = 1.0/mu0;  // mu0 Ms = 1
    param.K = 0;
    param.K3 = 0;

    const timing prm_t(1.0, 1e-3, 1e-1);
    const AbsorbingEnds absorb;
    auto zero_field = []() -> Eigen::Matrix<double,DIM,Tetra::NPI>
        { return Eigen::Matrix<double,DIM,Tetra::NPI>::Zero(); };

    // begin code to test
    param.DMI = 0;
    t.integrales(param, prm_t, zero_field, IDX_UNDEF, 0, absorb);
    Eigen::Matrix<double,2*Tetra::N,1> Lp = -t.Lp;
    param.DMI = 0.5 + distrib(gen);
    t.integrales(param, prm_t, zero_field, IDX_UNDEF, 0, absorb);
    Lp += t.Lp;
    // end code to test

    auto energy = [&t, &param]()
        {
        Eigen::Matrix<double,DIM,Tetra::NPI> u, dudx, dudy, dudz;
        t.interpolation(Nodes::get_u<CURRENT>, u, dudx, dudy, dudz);
        Eigen::Matrix<double,DIM,Tetra::NPI> rot_u = t.rot_U(dudx, dudy, dudz);
        return t.DMIBulkEnergy(param, u, rot_u);
        };
    // opposite of the derivative of the energy with respect to u at node n, along dir
    auto force = [&energy](Nodes::Node &n, const Eigen::Vector3d &dir)
        {
        const Eigen::Vector3d u0 = n.d[CURRENT].u;
        n.d[CURRENT].u = u0 + dir;
        const double E_plus = energy();
        n.d[CURRENT].u = u0 - dir;
        const double E_minus = energy();
        n.d[CURRENT].u = u0;
        return -0.5*(E_plus - E_minus);
        };

    for (int i = 0; i < Tetra::N; i++)
        {
        // Lp contains the projections on eq, then on ep; the tetrahedron may have permuted its nodes
        Nodes::Node &n = node[t.ind[i]];
        BOOST_TEST(fabs(Lp[i] - force(n, n.eq)) <= 1e-13);
        BOOST_TEST(fabs(Lp[Tetra::N + i] - force(n, n.ep)) <= 1e-13);
        }
    }

/** test of the interfacial DMI energy: math expression of the density, and consistency with the
 * field: the energy is a quadratic form of the nodal magnetization, hence (Euler)
 * sum_i u_i.dE/du_i = 2E, and since BE = -1/Js dE/du, E = -Js/2 sum_i u_i.BE_i
 * */
BOOST_AUTO_TEST_CASE(DMIInterfEnergy)
    {
    using namespace Nodes;
    const int nbNod = 4;
    std::vector<Nodes::Node> node;
    dummyNodes<nbNod>(node);

    unsigned sd = my_seed();
    std::mt19937 gen(sd);
    std::uniform_real_distribution<> distrib(0.0, 1.0);

    for (int i = 0; i < nbNod; i++)
        { node[i].d[NEXT].u = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen)); }

    // carefull with indices (starting from 1)
    Tetra::Tet t(node, 0, {1, 2, 3, 4});
    Tetra::prm param;
    param.DMI_interf = distrib(gen);
    param.DMI_interf_n = rand_vec3d(M_PI * distrib(gen), 2 * M_PI * distrib(gen));
    const Eigen::Vector3d &n = param.DMI_interf_n;
    const double Js = distrib(gen);

    Eigen::Matrix<double,DIM,Tetra::NPI> u;
    Eigen::Matrix<double,DIM,Tetra::NPI> dudx;
    Eigen::Matrix<double,DIM,Tetra::NPI> dudy;
    Eigen::Matrix<double,DIM,Tetra::NPI> dudz;
    t.interpolation(Nodes::get_u<NEXT>, u, dudx, dudy, dudz);
    // begin code to test
    double val_to_test = t.DMIInterfEnergy(param, u, dudx, dudy, dudz);
    // end code to test

    // the terms of the density cancel each other: rounding errors are compared to the sum of
    // their absolute values
    double E_ref = 0, E_scale = 0;
    for (int npi = 0; npi < Tetra::NPI; npi++)
        {
        // e = D n_j (u_i d_i u_j - u_j d_i u_i)
        const double c = param.DMI_interf*t.weight[npi];
        const Eigen::Matrix<double,DIM,Tetra::NPI> *du[DIM] = {&dudx, &dudy, &dudz};
        for (int i = 0; i < DIM; i++)
            for (int j = 0; j < DIM; j++)
                {
                const double t1 = n(j)*u(i,npi)*(*du[i])(j,npi);
                const double t2 = -n(j)*u(j,npi)*(*du[i])(i,npi);
                E_ref += c*(t1 + t2);
                E_scale += fabs(c)*(fabs(t1) + fabs(t2)); // one Gauss weight is negative
                }
        }
    BOOST_TEST(fabs(val_to_test - E_ref) <= 100*UT_TOL*E_scale);

    Eigen::Matrix<double,DIM,Tetra::N> BE;
    BE.setZero();
    t.DMI_interf_BE(param.DMI_interf/Js, n, u, dudx, dudy, dudz, BE);
    double uBE = 0;
    for (int i = 0; i < Tetra::N; i++)
        { uBE += node[i].d[NEXT].u.dot(BE.col(i)); }
    BOOST_TEST(fabs(val_to_test + 0.5*Js*uBE) <= 100*UT_TOL*E_scale);
    }

BOOST_AUTO_TEST_SUITE_END()
