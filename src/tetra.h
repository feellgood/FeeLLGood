#ifndef tetra_h
#define tetra_h

/** \file tetra.h
  \brief namespace Tetra
  header containing Tet class, some constants, and integrales
 */

#include <set>

#include "absorbing_ends.h"
#include "triangle.h"
#include "node.h"
#include "time_integration.h"
#include "element.h"

/** \namespace Tetra
 to grab altogether some constants for struct Tet
 */
namespace Tetra
    {
 /** this constant is defined from config.h.in, it is used to check the
                    validity of the tetrahedreon, a degeneracy test */
constexpr double epsilon = EPSILON;

constexpr int N = 4;   /**< number of vertices */

#if ONE_GAUSS_POINT
    constexpr int NPI = 1; /**< number of Gauss points = 1 : single point integration at barycentre
                             of tetrahedron */

    constexpr double A = 1. / 4.;           /**< barycentric coordinate for single Gauss point */
    constexpr double u[NPI] = {A};          /**< u coordinate of single Gauss point at barycenter */
    constexpr double v[NPI] = {A};          /**< v coordinate of single Gauss point at barycenter */
    constexpr double w[NPI] = {A};          /**< w coordinate of single Gauss point at barycenter */
    constexpr double pds[NPI] = {1./6.};    /**< weight for single point integration
                                              (volume of reference tetrahedron) */

    /** All shape functions are equal to 1/4 at barycenter */
    constexpr double a[N][NPI] = {{1. - u[0] - v[0] - w[0]},
                              {u[0]},
                              {v[0]},
                              {w[0]}};

    /** eigen constant matrix a - shape functions evaluated at Gauss point */
    const Eigen::Matrix<double,N,NPI> eigen_a = (Eigen::MatrixXd(N,NPI) << a[0][0],
                                                                       a[1][0],
                                                                       a[2][0],
                                                                       a[3][0] ).finished();
#else
    constexpr int NPI = 5; /**< number of Gauss points = 5  */

    constexpr double A = 1. / 4.;                /**< constant to build hat functions */
    constexpr double B = 1. / 6.;                /**< constant to build hat functions */
    constexpr double C = 1. / 2.;                /**< constant to build hat functions */
    constexpr double D = -2. / 15.;              /**< constant to build hat functions */
    constexpr double E = 3. / 40.;               /**< constant to build hat functions */
    constexpr double u[NPI] = {A, B, B, B, C};   /**< some constants to build hat functions */
    constexpr double v[NPI] = {A, B, B, C, B};   /**< some constants to build hat functions */
    constexpr double w[NPI] = {A, B, C, B, B};   /**< some constants to build hat functions */
    constexpr double pds[NPI] = {D, E, E, E, E}; /**< constant weights to build hat functions */

    /** constant matrix \f$ j:0.. NPI-1 \f$
    a[0][j]   = 1.-u[j]-v[j]-w[j];
    a[1][j]   = u[j];
    a[2][j]   = v[j];
    a[3][j]   = w[j];
    */
    constexpr double a[N][NPI] = {{1. - u[0] - v[0] - w[0], 1. - u[1] - v[1] - w[1],
                                   1. - u[2] - v[2] - w[2], 1. - u[3] - v[3] - w[3],
                                   1. - u[4] - v[4] - w[4]},
                                  {u[0], u[1], u[2], u[3], u[4]},
                                  {v[0], v[1], v[2], v[3], v[4]},
                                  {w[0], w[1], w[2], w[3], w[4]}};

    /** eigen constant matrix a */
    const Eigen::Matrix<double,N,NPI> eigen_a =
            (Eigen::MatrixXd(N,NPI) << a[0][0], a[0][1], a[0][2], a[0][3], a[0][4],
                                       a[1][0], a[1][1], a[1][2], a[1][3], a[1][4],
                                       a[2][0], a[2][1], a[2][2], a[2][3], a[2][4],
                                       a[3][0], a[3][1], a[3][2], a[3][3], a[3][4] ).finished();
#endif

/** \class prm
region number and material constants
*/
struct prm
    {
    std::string regName; /**< region name */
    double alpha_LLG;    /**< \f$ \alpha \f$ damping parameter, dimensionless */
    double A;            /**< exchange constant stiffness in [Joule per meter] = kg m^1 s^-2 */
    double DMI;          /**< DMI bulk in J m^-2 */
    double DMI_interf_D = 0;         /**< interfacial DMI constant in J m^-1 (settings key
                                       DMI_interfacial.D) */
    double DMI_interf_thickness = 0; /**< thickness of the magnetic layer in m (settings key
                                       DMI_interfacial.thickness) */
    Eigen::Vector3d DMI_interf_n = Eigen::Vector3d::Zero(); /**< unit normal of the interface,
                                       oriented from the ferromagnet towards the heavy metal
                                       (settings key DMI_interfacial.normal) */
    double DMI_interf = 0; /**< effective interfacial DMI in J m^-2:
                             DMI_interf_D/DMI_interf_thickness, zero when DMI_interf_D is zero */
    double Ms;           /**< Magnetization at saturation in [Ms] = A m^-1 if Ms<=0 the
                           the region is non magnetic */
    double K;            /**< uniaxial anisotropy constant */
    Eigen::Vector3d uk;  /**< uniaxial anisotropy axis */

    double K3;           /**< cubic anisotropy constant */
    Eigen::Matrix3d e;   /**< base vectors for cubic anisotropy */

    double P;            /**< spin diffusion polarization rate, dimensionless */
    double N0;           /**< density of states at Fermi level
                           in [Energy]^-1 [Volume]^-1 = kg^-1 m^-5 s^2 */
    double sigma;        /**< electrical conductivity
                           in [Siemens per meter] = kg^-1 m^-3 s^3 A^2  */
    double lsd;          /**< diffusion length related to s-d coupling in a magnetic material m^1 */
    double lsf;          /**< spin diffusion length in a metal (magnetic or not) m^1 */

    double volume = 0; /**< total volume of the region */

    /** true if the region is selected in absorbing_ends (set by the mesh): its damping is then
     * modified by the absorbing ends of the settings, passed to Tet::integrales */
    bool absorbing = false;

    void infos(void);  /**< print the struct parameters */
    };

/** \class Tet
Tet is a tetrahedron. It must not be flat. The list of its nodes is ordered in a way that enforces
this spatial orientation:
```
0───1
│╲ ╱│
│ ╲ │
│╱ ╲│
3───2
```
The face (0, 1, 2) is oriented inwards: the nodes are arranged counterclockwise when seen from
inside the tetrahedron. The orientation of the other faces are:
 - (1, 2, 3): outwards
 - (2, 3, 0): inwards
 - (3, 0, 1): outwards

*/
class Tet : public element<N,NPI>
    {
public:
    /** constructor. It initializes weight hat function with weights \f$ w_i = |J| p_i \f$
    with  \f$ p_i = pds[i] = (D,E,E,E,E) \f$ and dad(x|y|z) if \f$ | detJ | < \epsilon \f$ jacobian
    is considered degenerated
    If NPI=1 (single Gauss point) then w[0] is the tetrahedron volume
    unit tests : Tet_constructor; Tet_inner_tables
    */
    inline Tet(const std::vector<Nodes::Node> &_p_node /**< vector of nodes */,
               const int _idx /**< [in] region index in region vector */,
               const std::initializer_list<int> _i /**< [in] node index */)
        : element<N,NPI>(_p_node,_idx,_i), idx(0)
        {
        Kp.setZero();
        Lp.setZero();
        if (existNodes())
            {
            orientate(); // enforce the correct orientation

            Eigen::Matrix3d J;
            double detJ = Jacobian(J);
            Eigen::Matrix<double,N,Nodes::DIM> dadu; // Shape function derivatives
                                                     // (constant for linear tetrahedron)
            dadu << -1., -1., -1., 1., 0., 0., 0., 1., 0., 0., 0., 1.;
            da = dadu * J.inverse();

            for (int j = 0; j < NPI; j++)
                { weight[j] = detJ * Tetra::pds[j]; }// if NPI=1 weight[0] is the tetrahedron volume
            // do nothing lambda's (usefull for spin transfer torque)
            extraField = [] ( const Eigen::Ref<const Eigen::Matrix<double,Nodes::DIM,Tetra::NPI>> ) {};
            }
        else
            { std::cerr<<"Error: Tet constructor has out of bound index\n"; }
        }

    /** local hat functions matrix, initialized by constructor: da = dadu * inverse(Jacobian)
     * For linear tetrahedron, gradients are constant in the element */
    Eigen::Matrix<double,N,Nodes::DIM> da;

    /** matrix for integrales */
    Eigen::Matrix<double,2*N,2*N> Kp;

    /** vector for integrales */
    Eigen::Matrix<double,2*N,1> Lp;

    /** interpolation for scalar field : the getter function is given as a parameter in order to
     * know what part of the node you want to interpolate
     * If single Gauss point evaluates scalar at barycenter
     * */
    inline void interpolation(const std::function<double(Nodes::Node)>& getter,
                              Eigen::Ref<Eigen::Matrix<double,NPI,1>> result) const
        {
        Eigen::Matrix<double,N,1> scalar_nod;
        for (int i = 0; i < N; i++) scalar_nod(i) = getter(getNode(i));
        result = scalar_nod.transpose() * eigen_a;
        }

    /** interpolation for 3D vector field and a tensor : getter function is given as a parameter to
     * know what part of the node you want to interpolate */
    inline void interpolation(const std::function<Eigen::Vector3d(Nodes::Node)>& getter,
                              Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> result,
                              Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> Tx,
                              Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> Ty,
                              Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> Tz) const
        {
        Eigen::Matrix<double,Nodes::DIM,N> vec_nod;
        for (int i = 0; i < N; i++) vec_nod.col(i) = getter(getNode(i));

        result = vec_nod * eigen_a;// interpolated value at Gauss point

        //Spatial derivatives: constant for linear elements, evaluated at any point including Gauss
        //point
        Tx = vec_nod * (da.col(Nodes::IDX_X)).replicate(1,NPI);
        Ty = vec_nod * (da.col(Nodes::IDX_Y)).replicate(1,NPI);
        Tz = vec_nod * (da.col(Nodes::IDX_Z)).replicate(1,NPI);
        }

    /** interpolation for components of a field : the getter function is given as a parameter in
     * order to know what part of the node you want to interpolate
     * Computes gradient at single Gauss point, constant for linear tetrahedron */
    inline void interpolation_field(const std::function<double(Nodes::Node)>& getter,
                                    Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> X) const
        {
        Eigen::Matrix<double,N,1> scalar_nod;
        for (int i = 0; i < N; i++) scalar_nod(i) = getter(getNode(i));
        
        X.setZero();
        for (int j = 0; j < NPI; j++)
            {
            for (int i = 0; i < N; i++)
                {
                X.col(j) -= (scalar_nod[i] * da.row(i));
                }
            }
        }

    /** interpolation for the component idx of a field : the getter function is given as a parameter
     * in order to know what part of the node you want to interpolate */
    inline void interpolation(const std::function<double(Nodes::Node, Nodes::index)>& getter,
            const Nodes::index idx, Eigen::Ref<Eigen::Matrix<double,Tetra::NPI,1>> result) const
        {
        Eigen::Matrix<double,N,1> scalar_nod;

        for (int i = 0; i < N; i++)
            {
            scalar_nod[i] = getter(getNode(i),idx);
            }
        result = scalar_nod.transpose() * eigen_a;
        }
    
    /** AE matrix filling with exchange contributions, diagonal contributions and magnetization
     contribution
     AE has a block structure:
    ( E -Z +Y)
    ( +Z E -X)
    ( -Y +X E)
    E X Y Z are N*N matrices
    E is the sum of the exchange contribution and modified alpha (scheme stabilizer) on its diagonal
    X Y Z are diagonal matrices with magnetization component contributions
     */
    void lumping(const Eigen::Ref<const Eigen::Matrix<double,NPI,1>> alpha_eff, double prefactor,
                  Eigen::Ref<Eigen::Matrix<double,3*N,3*N>> AE ) const;

    /**
     * computes elementary N*N matrix block
     * returns Id⊗x + c Sum_i w_i da*transpose(da)
     * */
    Eigen::Matrix<double,N,N> calcDiagBlock(const double c,
                                              const Eigen::Matrix<double,N,1> &x) const;

    /**
     * computes elementary diagonal elementary block (stored in a N vector)
     * returns m(idx) on the nodes, with m(idx) a component of the magnetization
     * */
    Eigen::Matrix<double,N,1> calcOffDiagBlock(const Nodes::index idx) const;


    /** computes off diagonal DMI bulk contributions and add them to matrix AE */
    void DMI_bulk_OffDiag(timing const &prm_t, const double DMIbulk_bis,
                          Eigen::Ref<Eigen::Matrix<double,3*N,3*N>> AE) const;

    /** add DMI bulk contribution to BE */
    void DMI_bulk_BE(const double cst,
			         Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> U,
                     Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> rot_U,
			         //Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdx,
			         //Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdy,
			         //Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdz,
			         Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,N>> BE) const;

    /** computes off diagonal interfacial DMI contributions and add them to matrix AE,
     * Dbis is 2 DMI_interf/(mu0 Ms), n the unit normal of the interface */
    void DMI_interf_OffDiag(timing const &prm_t, const double Dbis,
                            const Eigen::Ref<const Eigen::Vector3d> n,
                            Eigen::Ref<Eigen::Matrix<double,3*N,3*N>> AE) const;

    /** add interfacial DMI contribution to BE, cst is DMI_interf/(mu0 Ms), n the unit normal of
     * the interface */
    void DMI_interf_BE(const double cst, const Eigen::Ref<const Eigen::Vector3d> n,
                       Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> U,
                       Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdx,
                       Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdy,
                       Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdz,
                       Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,N>> BE) const;

    /** add drift contribution due to eventual recentering to vectors BE, Vdrift is the drift
     * velocity in reduced time (physical velocity divided by gamma0), alpha is the damping at the
     * Gauss points */
    void add_drift_BE(const Eigen::Ref<const Eigen::Matrix<double,NPI,1>> alpha, double s_dt,
                      double Vdrift,
                      Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> U,
                      Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> V, 
                      Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUd_,
                      Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dVd_,
                      Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,N>> BE) const;

    /** return rot(magnetization) */
    Eigen::Matrix<double,Nodes::DIM,NPI> rot_U(Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdx,
                                               Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdy,
                                               Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdz) const;

    /**
    DMI bulk contribution to dot(u,Heff): return Dbis*dot(magnetization,rot(magnetization))
    */
    Eigen::Matrix<double,NPI,1> calc_uH_DMI_bulk(const double Dbis,
                                                 Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> U,
                                                 Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> rot_U) const;

    /**
    interfacial DMI contribution to dot(u,Heff), n is the unit normal of the interface:
    return Dbis*((u.n) div(u) - u.grad(u.n)); the derivatives along n cancel out
    */
    Eigen::Matrix<double,NPI,1> calc_uH_DMI_interf(const double Dbis,
                                                   const Eigen::Ref<const Eigen::Vector3d> n,
                                                   Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> U,
                                                   Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdx,
                                                   Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdy,
                                                   Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dUdz) const;

    /** append(+=) H_aniso for uniaxial anisotropy contribution, returns contribution to uHeff (used
     * to compute the stabilizing effective damping) */
    Eigen::Matrix<double,NPI,1> calc_aniso_uniax(const Eigen::Ref<const Eigen::Vector3d> uk,
            const double Kbis, const double s_dt,
            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> U,
            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> V,
            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> H_aniso) const;

    /** append(+=) H_aniso for cubic anisotropy contribution, returns contribution to uHeff (used to
     * compute the stabilizing effective damping) */
    Eigen::Matrix<double,NPI,1> calc_aniso_cub(const Eigen::Ref<const Eigen::Matrix3d> e /**< [in] base vectors */,
            const double K3bis /**< [in] cubic anisotropy coefficient */,
            const double s_dt /**< [in] THETA*dt */,
            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> U /**< [in] magnetization */,
            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> V /**< [in] */,
            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> H_aniso /**< [out] effective cubic anisotropy field */) const;

    /** return the second order term of the spin accumulation field Hst: the
     * derivative of its tangent part in the direction V, -(U.Hst) V; and V
     * the velocity du/dtau, both in reduced time */
    Eigen::Matrix<double,Nodes::DIM,NPI> Hst_order2_contribution(const Eigen::Ref<const Eigen::Matrix<double,Nodes::DIM,NPI>> Hst/**< [in] */,
            const Eigen::Ref<const Eigen::Matrix<double,Nodes::DIM,NPI>> U /**< [in] magnetization */,
            const Eigen::Ref<const Eigen::Matrix<double,Nodes::DIM,NPI>> V/**< [in] */) const;

    /** computes the integral contribution of the tetrahedron to the evolution of the magnetization
     * calc_Hext is a function that returns external H field defined on gauss points, absorb are
     * the absorbing ends of the settings, used if param.absorbing is true
     */
    void integrales( const Tetra::prm &param, const timing &prm_t,
                    const std::function< Eigen::Matrix<double,Nodes::DIM,NPI> (void)>& calc_Hext,
                    Nodes::index idx_dir, double Vdrift, const AbsorbingEnds &absorb);

    /** exchange energy of the tetrahedron */
    double exchangeEnergy(const Tetra::prm &param,
                          Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudx,
                          Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudy,
                          Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudz) const;

    /** DMI bulk energy of the tetrahedron */
	double DMIBulkEnergy(const Tetra::prm &param,
	                     Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> u,
                         Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> rot_u) const;

    /** interfacial DMI energy of the tetrahedron */
    double DMIInterfEnergy(const Tetra::prm &param,
                           Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> u,
                           Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudx,
                           Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudy,
                           Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudz) const;

    /** uniaxial anisotropy energy of the tetrahedron */
    double uniaxialAnisotropyEnergy(const Tetra::prm &param,
            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> u) const;

    /** cubic anisotropy energy of the tetrahedron */
    double cubicAnisotropyEnergy(const Tetra::prm &param,
            Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> u) const;

    /** computes volume charges, the divergence of the magnetization, returns result */
    Eigen::Matrix<double,Tetra::NPI,1> charges(const double &Ms,
            const std::function<Eigen::Vector3d(const Nodes::Node&)> &getter) const override;

    /** demagnetizing energy of the tetrahedron */
    double demagEnergy(const Tetra::prm &param,
                       Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudx,
                       Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudy,
                       Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> dudz,
                       Eigen::Ref<Eigen::Matrix<double,NPI,1>> phi) const;

    /** zeeman energy of the tetrahedron for a constant Hext */
    double zeemanEnergy(const Tetra::prm &param  /**< [in] */,
            const Eigen::Ref<const Eigen::Vector3d> Hext /**< [in] constant applied field */,
            const Eigen::Ref<const Eigen::Matrix<double,Nodes::DIM,Tetra::NPI>> u /**< [in] */) const;

    /** zeeman energy of the tetrahedron for a varying Hext */
    double zeemanEnergy(const Tetra::prm &param /**< [in] */,
                        double fieldAmp /**< [in] applied field amplitude, may be time dependant */,
                        const std::vector<Eigen::Matrix<double,Nodes::DIM,Tetra::NPI>> &spaceField
                        /**< [in] space varying applied field */,
                        const Eigen::Ref<const Eigen::Matrix<double,Nodes::DIM,Tetra::NPI>> u
                        /**< [in] magnetization at Gauss points */) const;

    /** \return \f$ |J| \f$ build Jacobian \f$ J \f$ */
    double Jacobian(Eigen::Ref<Eigen::Matrix3d> J) const;

    /** returns volume of the tetrahedron ; unit test Tet_calc_vol */
    double calc_vol(void) const;

    /** idx is the index of the tetrahedron in the vector of tetrahedron */
    int idx;

    /** do a += to the effective field H, to add contributions as spin transfert torque Hst */
    std::function<void( Eigen::Ref<Eigen::Matrix<double,Nodes::DIM,NPI>> H)> extraField;

    /** returns gauss points  */
    Eigen::Matrix<double,Nodes::DIM,NPI> getPtGauss(void) const override
        {
        Eigen::Matrix<double,Nodes::DIM,N> vec_nod;
        for (int i = 0; i < N; i++)
            {
            vec_nod.col(i) << getNode(i).p;
            }
        return vec_nod*eigen_a;
        }

    /** returns grad(V) */
    Eigen::Matrix<double,Nodes::DIM,NPI> gradV(const std::vector<double> &V) const;

private:
    /** Enforce the correct orientation by swapping nodes if needed. */
    void orientate(void) override;
    };  // end class Tetra

}   // end namespace Tetra

#endif /* tetra_h */
