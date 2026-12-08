/**
  Elementary matrix Calculation for a tetrahedron element
 */

#include <set>

#include "config.h"  // to get gamma0 constant
#include "tetra.h"
#include "time_integration.h"

using namespace Tetra;
using namespace Nodes;

void prm::infos(void)
    {
    using std::cout;
    cout << "volume region name = " << regName;
    if(Ms > 0)
        {
        cout << ", magnetic.\n";
        cout << "alpha_LLG = " << alpha_LLG << std::endl;
        cout << "A = " << A << std::endl;
        cout << "Ms = " << Ms << std::endl;

        if (DMI_interf_D != 0)
            {
            cout << "DMI_interfacial: D = " << DMI_interf_D << " J/m, thickness = "
                 << DMI_interf_thickness << " m, normal = [" << DMI_interf_n.transpose()
                 << "], D/thickness = " << DMI_interf << " J/m^2\n";
            }

        if (K != 0)
            {
            cout << "K*uk =" << K << "*[ " << uk << "]\n";
            }

        if (K3 != 0)
            {
            cout << "K3 = " << K3 << "; ex=[ " << e.col(IDX_X) << "], ey=[" << e.col(IDX_Y) << "], ez=[" << e.col(IDX_Z) << "]\n";
            }
        cout << "l_sd = " << lsd << std::endl;
        }
    else
        {
        cout << ", non magnetic metal.\n";
        cout << "l_sd = " << lsd << std::endl;
        cout << "l_sf = " << lsf << std::endl;
        cout << "polarization rate = " << P << std::endl;
        cout << "density of states at Fermi level = " << N0 << std::endl;
        cout << "sigma = " << sigma << std::endl;
        }
    }

Eigen::Matrix<double,Nodes::DIM,NPI> Tet::gradV(const std::vector<double> &V) const
    {
    Eigen::Matrix<double,N,1> _V;
    for (int i = 0; i < N; i++)
        { _V[i] = V[ind[i]]; }
    Eigen::Matrix<double,Nodes::DIM,NPI> _gradV;
    _gradV.setZero();
    for (int npi = 0; npi < NPI; npi++)
        {
        for (int i = 0; i < N; i++)
            { _gradV.col(npi) += _V[i] * da.row(i); }
        }
    return _gradV;
    }

void Tet::lumping(const Eigen::Ref<const Eigen::Matrix<double,NPI,1>> alpha_eff,
                  const double prefactor,
                  Eigen::Ref<Eigen::Matrix<double,3*N,3*N>> AE ) const
    {
    // contrib is alpha contribution to the diagonal of AE; to help stabilizing the scheme, alpha is
    // modified
    Eigen::Matrix<double,N,1> contrib = eigen_a * weight.cwiseProduct(alpha_eff);
    Eigen::Matrix<double,N,N> exch_block = calcDiagBlock(prefactor,contrib);
    AE.block<N,N>(0,0) += exch_block;
    AE.block<N,N>(N,N) += exch_block;
    AE.block<N,N>(2*N,2*N) += exch_block;
      
    // off diagonal blocks are filled with magnetization components weighted products
    Eigen::Matrix<double,N,1> a_w = eigen_a * weight;
    Eigen::Matrix<double,N,1> diag = a_w.cwiseProduct(calcOffDiagBlock(IDX_X));
    AE.block<N,N>(N,2*N).diagonal() -= diag;
    AE.block<N,N>(2*N,N).diagonal() += diag;
    diag = a_w.cwiseProduct(calcOffDiagBlock(IDX_Y));
    AE.block<N,N>(0,2*N).diagonal() += diag;
    AE.block<N,N>(2*N,0).diagonal() -= diag;
    diag = a_w.cwiseProduct(calcOffDiagBlock(IDX_Z));
    AE.block<N,N>(0,N).diagonal() -= diag;
    AE.block<N,N>(N,0).diagonal() += diag;
    }

Eigen::Matrix<double,N,N> Tet::calcDiagBlock(const double c,
                                               const Eigen::Matrix<double,N,1> &x) const
    {
    Eigen::Matrix<double,N,N> result = da*da.transpose();
    result *= c*weight.sum();
    result.diagonal() += x;
    return result;
    }

Eigen::Matrix<double,N,1> Tet::calcOffDiagBlock(const Nodes::index idx) const
    {
    Eigen::Matrix<double,N,1> result;
    for (int i = 0; i < N; i++)
        result[i] = getNode(i).get_u(Nodes::CURRENT)[idx];
    return result;
    }

void Tet::DMI_bulk_OffDiag(timing const &prm_t, const double DMIbulk_bis,
                           Eigen::Ref<Eigen::Matrix<double,3*N,3*N>> AE) const
    {
    const double prefactor = prm_t.get_prefactor(); // carefull, prefactor is time dependant
    const double cst = prefactor*0.5*DMIbulk_bis;
    for (int npi = 0; npi < NPI; npi++)
        {
        const double c = cst*weight(npi);
        for(int i=0;i<N;i++)
            {
            const double ai = eigen_a(i,npi);
            for(int j=0;j<N;j++)
                {
                const double aj = eigen_a(j,npi);
                if (i != j)
                    {
                    Eigen::Vector3d D( da(i,IDX_X)*aj - ai*da(j,IDX_X),
                                       da(i,IDX_Y)*aj - ai*da(j,IDX_Y),
                                       da(i,IDX_Z)*aj - ai*da(j,IDX_Z) );
                    D *= c;
                    AE(  N+i, 2*N+j) -= D[IDX_X];
                    AE(2*N+i,   N+j) += D[IDX_X];

                    AE(    i, 2*N+j) += D[IDX_Y];
                    AE(2*N+i,     j) -= D[IDX_Y];

                    AE(    i,   N+j) -= D[IDX_Z];
                    AE(  N+i,     j) += D[IDX_Z];
                    }
                }
            }
        }
    }

void Tet::DMI_bulk_BE(const double cst,
        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> U,
        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> rot_U,
        Eigen::Ref<Eigen::Matrix<double,DIM,N>> BE) const
    {//cst is DMI_bulk/(mu0*Ms)
    for (int npi = 0; npi<NPI; npi++)
        {
        const double c_w = cst * weight[npi];
        for (int i = 0;i<N;i++)
            {
            const double ai = eigen_a(i,npi);
            // cst*[\omega \cdot (\nabla \times u) + u \cdot (\nabla \times \omega)]
            BE.col(i) += c_w *(ai*rot_U.col(npi) + U.col(npi).cross(da.row(i)));
            }
        }
    }

void Tet::DMI_interf_OffDiag(timing const &prm_t, const double Dbis,
                             const Eigen::Ref<const Eigen::Vector3d> n,
                             Eigen::Ref<Eigen::Matrix<double,3*N,3*N>> AE) const
    {
    /* the right hand side BE is linear in u: AE = -prefactor dBE/du (see DMI_interf_BE).
     * The 3x3 block coupling node i (row) to node j (column) is c (v n^T - n v^T),
     * with v = a_i grad(a_j) - a_j grad(a_i) */
    const double prefactor = prm_t.get_prefactor(); // carefull, prefactor is time dependant
    const double cst = prefactor*0.5*Dbis;
    for (int npi = 0; npi < NPI; npi++)
        {
        const double c = cst*weight(npi);
        for(int i=0;i<N;i++)
            {
            const double ai = eigen_a(i,npi);
            for(int j=0;j<N;j++)
                {
                const double aj = eigen_a(j,npi);
                const Eigen::Vector3d v = ai*da.row(j).transpose() - aj*da.row(i).transpose();
                const Eigen::Matrix3d block = c*(v*n.transpose() - n*v.transpose());
                for (int k = 0; k < DIM; k++)
                    for (int l = 0; l < DIM; l++)
                        { AE(k*N+i, l*N+j) += block(k,l); }
                }
            }
        }
    }

void Tet::DMI_interf_BE(const double cst, const Eigen::Ref<const Eigen::Vector3d> n,
                        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> U,
                        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUdx,
                        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUdy,
                        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUdz,
                        Eigen::Ref<Eigen::Matrix<double,DIM,N>> BE) const
    {
    /* energy density e = D (u.grad(u.n) - (u.n) div(u)), n unit normal of the interface (the
     * derivatives along n cancel out); BE = -1/(mu0 Ms) dE/du, derivative of the discrete energy
     * (no integration by parts):
     * cst [((w.n) div(u) - w.grad(u.n)) + ((u.n) div(w) - u.grad(w.n))] */
    for (int npi = 0; npi<NPI; npi++)
        {
        const double c_w = cst * weight[npi];
        Eigen::Matrix3d G; // G(k,l) = d u_k / d x_l
        G << dUdx.col(npi), dUdy.col(npi), dUdz.col(npi);
        const Eigen::Vector3d u = U.col(npi);
        const Eigen::Vector3d grad_un = G.transpose()*n; // grad(u.n)
        const double div_u = G.trace();
        const double un = u.dot(n);
        for (int i = 0;i<N;i++)
            {
            const double ai = eigen_a(i,npi);
            const Eigen::Vector3d dai = da.row(i).transpose();
            BE.col(i) += c_w*(ai*(div_u*n - grad_un) + un*dai - u.dot(dai)*n);
            }
        }
    }

void Tet::add_drift_BE(const Eigen::Ref<const Eigen::Matrix<double,NPI,1>> alpha,
                       const double s_dt, const double Vdrift,
                       Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> U,
                       Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> V, 
                       Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUd_,
                       Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dVd_,
                       Eigen::Ref<Eigen::Matrix<double,DIM,N>> BE) const
    {  // the artificial drift from eventual recentering is along x,y or z
    Eigen::Matrix<double,DIM,N> interim;

    for (int npi = 0; npi < NPI; npi++)
        {
        for (int i = 0; i < N; i++)
            {
            interim.col(i) = a[i][npi]*( alpha(npi)*dUd_.col(npi) + U.col(npi).cross(dUd_.col(npi))
                    + s_dt*(alpha(npi)*dVd_.col(npi) + U.col(npi).cross(dVd_.col(npi))
                        + V.col(npi).cross(dUd_.col(npi))) );
            }
        BE += Vdrift*weight[npi]*interim;
        }
    }

Eigen::Matrix<double,DIM,NPI> Tet::rot_U(Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUdx,
                                         Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUdy,
                                         Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUdz) const
    {
    Eigen::Matrix<double,DIM,NPI> tmp;
    for(int npi=0;npi<NPI;npi++)
        {
        tmp.col(npi) = Eigen::Vector3d(dUdy(IDX_Z,npi) - dUdz(IDX_Y,npi),
                                       dUdz(IDX_X,npi) - dUdx(IDX_Z,npi),
                                       dUdx(IDX_Y,npi) - dUdy(IDX_X,npi));
        }
    return tmp;
    }

Eigen::Matrix<double,NPI,1> Tet::calc_uH_DMI_bulk(const double Dbis, Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> U,
                                                                     Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> rot_U) const
    { // col to col dot product between U and Rot_U
    Eigen::Matrix<double,NPI,1> uH_DMI_bulk = U.cwiseProduct(rot_U).colwise().sum();
    return Dbis*uH_DMI_bulk;
    }

Eigen::Matrix<double,NPI,1> Tet::calc_uH_DMI_interf(const double Dbis,
                                                    const Eigen::Ref<const Eigen::Vector3d> n,
                                                    Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> U,
                                                    Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUdx,
                                                    Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUdy,
                                                    Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dUdz) const
    {
    Eigen::Matrix<double,NPI,1> result;
    for (int npi = 0; npi < NPI; npi++)
        {
        Eigen::Matrix3d G; // G(k,l) = d u_k / d x_l
        G << dUdx.col(npi), dUdy.col(npi), dUdz.col(npi);
        const Eigen::Vector3d u = U.col(npi);
        // (u.n) div(u) - u.grad(u.n)
        result[npi] = u.dot(n)*G.trace() - u.dot(G.transpose()*n);
        }
    return Dbis*result;
    }

Eigen::Matrix<double,NPI,1> Tet::calc_aniso_uniax(const Eigen::Ref<const Eigen::Vector3d> uk,
        const double Kbis,
        const double s_dt,
        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> U,
        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> V,
        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> H_aniso) const
    {
    for(int npi = 0;npi<NPI;npi++)
        { H_aniso.col(npi) += (Kbis * uk.dot( U.col(npi) + s_dt * V.col(npi))) * uk; }
    return Kbis * (U.transpose() * uk).array().square();
    }

Eigen::Matrix<double,NPI,1> Tet::calc_aniso_cub(const Eigen::Ref<const Eigen::Matrix3d> e,
                           const double K3bis, const double s_dt,
                           Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> U,
                           Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> V,
                           Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> H_aniso) const
    {
    /* cubic axes e_l as columns, a_l = e_l.u ; field H = -K3bis sum_l a_l (1 - a_l^2) e_l
     * second order term: exact derivative of H in the direction v,
     * H'(u)[v] = -K3bis sum_l (e_l.v) (1 - 3 a_l^2) e_l */

    Eigen::Matrix<double,NPI,1> result;
    for(int npi = 0;npi<NPI;npi++)
        {
        Eigen::Vector3d uk_u = e.transpose() * U.col(npi);
        Eigen::Vector3d uk_v = e.transpose() * V.col(npi);
        Eigen::Vector3d uk_uuu = uk_u.unaryExpr( [](const double x){ return x*(1.0 - x*x);} );
        Eigen::Vector3d dH = uk_v.cwiseProduct( Eigen::Vector3d(1, 1, 1)
                                                - 3*uk_u.cwiseProduct(uk_u) );

        H_aniso.col(npi) += -K3bis * e * (uk_uuu + s_dt * dH);
        result[npi] = uk_u.dot(uk_uuu);
        }
    return -K3bis*result;
    }

Eigen::Matrix<double,Nodes::DIM,NPI> Tet::Hst_order2_contribution(const Eigen::Ref<const Eigen::Matrix<double,DIM,NPI>> Hst,
                          const Eigen::Ref<const Eigen::Matrix<double,DIM,NPI>> U,
                          const Eigen::Ref<const Eigen::Matrix<double,DIM,NPI>> V) const
    {
    /* only the tangent part Hst - (u.Hst) u acts; its derivative in the direction v (tangent)
     * is -(u.Hst) v (the term along u vanishes after projection) */
    Eigen::Matrix<double,DIM,NPI> Hst_order2;

    for(int npi = 0;npi<NPI;npi++)
        { Hst_order2.col(npi) = -Hst.col(npi).dot(U.col(npi)) * V.col(npi); }
    return Hst_order2;
    }

void Tet::integrales(Tetra::prm const &param, timing const &prm_t,
                     const std::function< Eigen::Matrix<double,DIM,NPI> (void)>& calc_Hext,
                     const Nodes::index idx_dir, double Vdrift, const AbsorbingEnds &absorb)
    {
    const double Ms = param.Ms;
    const double Abis = 2.0 * param.A / (mu0*Ms);
    const double Dbis = 2.0 * param.DMI / (mu0*Ms);
    const double Dbis_interf = 2.0 * param.DMI_interf / (mu0*Ms);
    const double s_dt = THETA * prm_t.get_dt();  // reduced time step, theta from theta scheme in config.h.in
    // to be sure lambda is strictly superior to 0.5*(sq(DMI_bulk) + sq(DMI_interf))/sq(A)
    const double safety_factor = 1.1;
    const double lambda = safety_factor*0.5*(sq(param.DMI) + sq(param.DMI_interf))/sq(param.A);

    // damping at the Gauss points: alpha_LLG of the region, increased in the absorbing ends
    Eigen::Matrix<double,NPI,1> alpha;
    alpha.setConstant(param.alpha_LLG);
    if (param.absorbing)
        {
        const Eigen::Matrix<double,DIM,NPI> gauss = getPtGauss();
        for (int npi = 0; npi < NPI; npi++)
            { alpha(npi) = absorb.alpha(param.alpha_LLG, gauss(absorb.axis, npi)); }
        }

    /*-------------------- INTERPOLATION --------------------*/
    Eigen::Matrix<double,DIM,NPI> U,dUdx,dUdy,dUdz;
    interpolation(Nodes::get_u<CURRENT>, U, dUdx, dUdy, dUdz);
    Eigen::Matrix<double,Nodes::DIM,N> v_nod;
    for (int i = 0; i < N; i++)
        { v_nod.col(i) = Nodes::get_v<CURRENT>(getNode(i)); }
    Eigen::Matrix<double,DIM,NPI> V = v_nod * eigen_a;
    Eigen::Matrix<double,DIM,NPI> Hd;
    interpolation_field(Nodes::get_phi<CURRENT>, Hd);
    Eigen::Matrix<double,DIM,NPI> Hv;
    interpolation_field(Nodes::get_phiv<CURRENT>, Hv);
    /*-------------------- END INTERPOLATION ----------------*/
    Eigen::Matrix<double,NPI,1> uHeff = -Abis *( dUdx.colwise().squaredNorm()
            + dUdy.colwise().squaredNorm() + dUdz.colwise().squaredNorm());
    uHeff.array() += -Abis*lambda;

    Eigen::Matrix<double,DIM,NPI> H_aniso;
    H_aniso.setZero();

    if(param.K != 0)
        {
        double Kbis = 2.0 * param.K/(mu0*Ms);
        uHeff += calc_aniso_uniax(param.uk, Kbis, s_dt, U, V, H_aniso);
        }
    if(param.K3 != 0)
        {
        double K3bis = 2.0 * param.K3/(mu0*Ms);
        uHeff += calc_aniso_cub(param.e, K3bis, s_dt, U, V, H_aniso);
        }

    Eigen::Matrix<double,DIM,NPI> Heff = Hd + calc_Hext();
    Eigen::Matrix<double,DIM,NPI> H = Heff; // we need Hd+Hext for future computations
    Eigen::Matrix<double,DIM,NPI> Hst; // Hst is an effective field for spin accumulation
    Hst.setZero();
    extraField(Hst); // carefull, extrafield do a += like operation on Hst, not a =

    Heff += Hst;
    uHeff += (U.cwiseProduct(Heff)).colwise().sum();//dot product on each col of U and Heff

    Eigen::Matrix<double,NPI,1> a_eff;
    a_eff.setZero();
    Eigen::Matrix<double,3*N,3*N> AE;
    AE.setZero();
    Eigen::Matrix<double,DIM,N> BE;
    BE.setZero();

    if (lambda != 0)
        { a_eff.array() += Abis*lambda*prm_t.get_prefactor(); }
    if (param.DMI != 0)
        {
        Eigen::Matrix<double,DIM,NPI> rotU = rot_U(dUdx,dUdy,dUdz);
        Eigen::Matrix<double,NPI,1> uH_DMI_bulk = calc_uH_DMI_bulk(Dbis,U,rotU);
        uHeff += uH_DMI_bulk;
        DMI_bulk_OffDiag(prm_t, Dbis, AE);
        DMI_bulk_BE(0.5*Dbis,U,rotU,BE);
       	}
    if (param.DMI_interf != 0)
        {
        const Eigen::Vector3d &n = param.DMI_interf_n;
        uHeff += calc_uH_DMI_interf(Dbis_interf, n, U, dUdx, dUdy, dUdz);
        DMI_interf_OffDiag(prm_t, Dbis_interf, n, AE);
        DMI_interf_BE(0.5*Dbis_interf, n, U, dUdx, dUdy, dUdz, BE);
        }
    a_eff += prm_t.get_alpha_eff<NPI>(alpha, uHeff);

    lumping(a_eff, prm_t.get_prefactor() * Abis, AE);

    Eigen::Matrix<double,2*N,3*N> P;
    buildMatP(P);

    // Perm is a permutation that swaps the block-lines of P:
    //   Perm × P = ⎛Eqx Eqy Eqz⎞
    //              ⎝Epx Epy Epz⎠
    // This permutation makes the global linear system better conditioned.
    Eigen::PermutationMatrix<8> Perm;
    Perm.indices() = {4, 5, 6, 7, 0, 1, 2, 3};

    /*--------------------   PROJECTION: AE->Kp   --------------------*/
    Kp = Perm * P * AE * P.transpose();// with MKL installed this operation should call dgemm_direct
    
    /*********************   calculations on BE   *********************/
    if (idx_dir != IDX_UNDEF)
        {
        Eigen::Matrix<double,DIM,NPI>  dVd_dir = v_nod * (da.col(idx_dir)).replicate(1,NPI);
        if (idx_dir == IDX_Z)
            add_drift_BE(alpha, s_dt, Vdrift, U, V, dUdz, dVd_dir, BE);
        else if (idx_dir == IDX_Y)
            add_drift_BE(alpha, s_dt, Vdrift, U, V, dUdy, dVd_dir, BE);
        else if (idx_dir == IDX_X)
            add_drift_BE(alpha, s_dt, Vdrift, U, V, dUdx, dVd_dir, BE);
        }
    H += H_aniso + s_dt*(Hv + Hst_order2_contribution(Hst, U, V));

    for (int npi = 0; npi < NPI; npi++)
        {
        const double w = weight[npi];
        for (int i = 0; i < N; i++)
            {
            const double ai_w = w*a[i][npi];
            BE.col(i) -= w*Abis*(da(i,0)*dUdx.col(npi) + da(i,1)*dUdy.col(npi)
                    + da(i,2)*dUdz.col(npi));// exchange
            BE.col(i) += ai_w*(H.col(npi) + Hst.col(npi) ); // Hst contribution to BE
            }
        }

    /*--------------------   PROJECTION: BE->Lp   --------------------*/
    Lp = Perm * P * BE.reshaped<Eigen::RowMajor>();
    }

double Tet::exchangeEnergy(const Tetra::prm &param,
                           Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dudx,
                           Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dudy,
                           Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dudz) const
    {// partial reduction on columns with colwise()
    Eigen::Matrix<double,NPI,1> dens = dudx.colwise().squaredNorm()
                                     + dudy.colwise().squaredNorm()
                                     + dudz.colwise().squaredNorm();
    return param.A * weight.dot(dens);
    }

double Tet::DMIBulkEnergy(const Tetra::prm &param,
			              Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> u,
			              Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> rot_u) const
	{// DMI bulk constant is already in the return value of calc_uH_DMI_bulk
    return -weight.dot(calc_uH_DMI_bulk(param.DMI,u,rot_u));
    }

double Tet::DMIInterfEnergy(const Tetra::prm &param,
                            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> u,
                            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudx,
                            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudy,
                            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudz) const
    {// e = D (u.grad(u.n) - (u.n) div(u)) = -D times the value of calc_uH_DMI_interf for Dbis = 1
    return -weight.dot(calc_uH_DMI_interf(param.DMI_interf, param.DMI_interf_n, u, dudx, dudy, dudz));
    }

double Tet::uniaxialAnisotropyEnergy(const Tetra::prm &param,
        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> u) const
    {
    Eigen::Matrix<double,NPI,1> dens;

    for (int npi = 0; npi < NPI; npi++)
        { dens[npi] = sq( param.uk.dot( u.col(npi) )); }
    return -param.K*weight.dot(dens);
    }

double Tet::cubicAnisotropyEnergy(const Tetra::prm &param,
        Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> u) const
    {
    Eigen::Matrix<double,NPI,1> dens;

    for (int npi = 0; npi < NPI; npi++)
        {
        Eigen::Vector3d m = u.col(npi);
        // cosinus directeurs
        double al0 = m.dot(param.e.col(IDX_X));
        double al1 = m.dot(param.e.col(IDX_Y));
        double al2 = m.dot(param.e.col(IDX_Z));
        dens[npi] = sq(al0 * al1) + sq(al1 * al2) + sq(al2 * al0);
        }
    return param.K3*weight.dot(dens);
    }

Eigen::Matrix<double,Tetra::NPI,1> Tet::charges(const double &Ms,
             const std::function<Eigen::Vector3d(const Nodes::Node&)> &getter) const
    {
    Eigen::Matrix<double,Nodes::DIM,N> vec_nod;
    for (int i = 0; i < N; i++)
        { vec_nod.col(i) = getter(getNode(i)); }

    double dud_sum = (vec_nod.row(IDX_X)).dot( da.col(IDX_X) )
                   + (vec_nod.row(IDX_Y)).dot( da.col(IDX_Y) )
                   + (vec_nod.row(IDX_Z)).dot( da.col(IDX_Z) );
    
    return -Ms*weight*dud_sum;
    }

double Tet::demagEnergy(const Tetra::prm &param,
                       Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dudx,
                       Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dudy,
                       Eigen::Ref<Eigen::Matrix<double,DIM,NPI>> dudz,
                       Eigen::Ref<Eigen::Matrix<double,NPI,1>> phi) const
    {
    Eigen::Matrix<double,NPI,1> dens;

    for (int npi = 0; npi < NPI; npi++)
        { dens[npi] = (dudx(0,npi) + dudy(1,npi) + dudz(2,npi)) * phi[npi]; }
    return -0.5*mu0*param.Ms*weight.dot(dens);
    }

double Tet::zeemanEnergy(const Tetra::prm &param, const Eigen::Ref<const Eigen::Vector3d> Hext,
                        const Eigen::Ref<const Eigen::Matrix<double,Nodes::DIM,Tetra::NPI>> u) const
    {
    Eigen::Matrix<double,NPI,1> dens = u.transpose() * Hext;

    return -mu0*param.Ms*weight.dot(dens);
    }

double Tet::zeemanEnergy(Tetra::prm const &param, const double fieldAmp,
        const std::vector<Eigen::Matrix<double,Nodes::DIM,Tetra::NPI>> &spaceField,
        const Eigen::Ref<const Eigen::Matrix<double,Nodes::DIM,Tetra::NPI>> u) const
    {
    Eigen::Matrix<double,DIM,NPI> Hext = spaceField[idx];
    Eigen::Matrix<double,NPI,1> dens = u.cwiseProduct(Hext).colwise().sum(); // dot product column
                                                                             // to column

    return -mu0*param.Ms*fieldAmp*weight.dot(dens);
    }

double Tet::Jacobian(Eigen::Ref<Eigen::Matrix3d> J) const
    {
    Eigen::Vector3d p0p1 = getNode(1).p - getNode(0).p;
    Eigen::Vector3d p0p2 = getNode(2).p - getNode(0).p;
    Eigen::Vector3d p0p3 = getNode(3).p - getNode(0).p;
    J(0,0) = p0p1.x();
    J(0,1) = p0p2.x();
    J(0,2) = p0p3.x();
    J(1,0) = p0p1.y();
    J(1,1) = p0p2.y();
    J(1,2) = p0p3.y();
    J(2,0) = p0p1.z();
    J(2,1) = p0p2.z();
    J(2,2) = p0p3.z();
    return J.determinant();
    }

void Tet::orientate(void)
    {
    Eigen::Vector3d p0p1 = getNode(1).p - getNode(0).p;
    Eigen::Vector3d p0p2 = getNode(2).p - getNode(0).p;
    Eigen::Vector3d p0p3 = getNode(3).p - getNode(0).p;
    const double mixed_prod = p0p1.dot(p0p2.cross(p0p3));
    if ( fabs(mixed_prod) < Tetra::epsilon )
        {
        std::cerr << "Singular tetrahedron: mixed product= " << mixed_prod << std::endl;
        element::infos();
        SYSTEM_ERROR;
        }
    else if ( mixed_prod < 0.0)
        { std::swap(ind[2], ind[3]); }
    }

double Tet::calc_vol(void) const
    { return weight.sum(); }
