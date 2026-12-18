#ifndef linear_algebra_h
#define linear_algebra_h

/** \file linear_algebra.h
\brief secondary header, it grabs altogether the linear algebra by the solver to apply fem method
<br> It encapsulates the calls to algebra BiCGSTAB solver, the assemblage and projection of the
matrix for all elements
<br> projection and matrix assembly is multithreaded for tetrahedron, monothread for triangle
*/
#include <random>
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#include <execution>
#pragma GCC diagnostic pop

#include "config.h"

#include "settings.h"
#include "solver.h"
#include "node.h"
#include "tetra.h"

/**dimensionnality of the micromagnetic problem */
const int DIM_PB_MAG = 2;

/** \class LinAlgebra
convenient class to grab altogether some part of the calculations involved using algebra::bicg
solver at each timestep. The solver is handled by solver method, and is using algebra sparse
matrices(Row major). Times are reduced times, the unknown is the velocity du/dtau in reduced time.
The bicg algorithm is monitored by iter object.
When debugging it might be usefull to set iter verbosity differently from LinAlgebra Solver (see
constructor list initialization)
*/
class LinAlgebra : public solver<DIM_PB_MAG>
    {
public:
    /** constructor
    When debugging it might be usefull to set iter verbosity differently
    */
    LinAlgebra(Settings &s /**< [in] */, Mesh::mesh &my_msh /**< [in] */)
        : solver<DIM_PB_MAG>(
            my_msh, s.paramTetra, s.paramTriangle, "bicg_dir_prec", s.TOL, s.verbose, s.MAXITER,
            [this](const Mesh::Edge edge){ return msh->magNode[edge.first] && msh->magNode[edge.second]; }
        ),
        verbose(s.verbose),
        extSpaceField(my_msh.extSpaceField),
        absorb(s.absorb)
        {
        Xw.resize(2 * NOD);
        base_projection();
        if (!s.recenter)
            { idx_dir = Nodes::IDX_UNDEF; }
        else
            { idx_dir = s.recentering_direction; }

        for (int i = 0; i < NOD; i++)
            {
            if(!my_msh.magNode[i])
                {
                lvd.push_back(2 * i    );
                lvd.push_back(2 * i + 1);
                }
            }
        lvd.shrink_to_fit();
        }

    /** check LLG boundary conditions */
    void checkBoundaryConditions(void) const override {}

    /** computes inner data structures of tetraedrons and triangular triangles (K matrices and L
    vectors) this member function is overloaded to fit to two different situations, either if
    std::function passed to element = tetra is corresponding to the simple case of constant external
    field applied to the magnetic region or space dependant. Here is the constant space applied
    field.
    */
    void prepareElements(const Eigen::Vector3d &Hext /**< [in] applied field */,
                         const timing &t_prm /**< [in] */) const;

    /** computes inner data structures of tetraedrons and triangular triangles (K matrices and L
    vectors) this member function is overloaded to fit to two different situations, either if
    std::function passed to element = tetra is corresponding to the simple case of constant external
    field applied to the magnetic region or space dependant. Here is the variable space applied
    field.
    */
    void prepareElements(const double A_Hext /**< [in] amplitude applied field (might be time
                                               dependant)*/,
                         const timing &t_prm /**< [in] */) const;

    /** build init guess for bicg solver */
    void buildInitGuess(std::vector<double> &G/**< [out] */) const;

    /** call the solver, uses stabilized biconjugate gradient solver (bicg) with a block diagonal
     * preconditioner (2x2 block of each node), sparse matrix and vector are filled with
     * multiThreading. Sparse matrix is row major. */
    bool solve(const timing &t_prm /**< [in] */);

    /** setter for DW_dz */
    inline void set_DW_vz(const double vz /**< [in] */)
        { DW_vz = vz; }

    /** getter for v_max */
    inline double get_v_max(void) const
        { return v_max; }

    /** computes local vector basis {ep,eq} in the tangeant plane for projection on the elements */
    void base_projection() const;

private:
    /** recentering index direction if any */
    Nodes::index idx_dir;

    /** solution of the system to solve */
    std::vector<double> Xw;

    /** verbosity */
    const int verbose;

    /** speed of the domain wall [m/s] */
    double DW_vz;

    /** maximum speed of the magnetization in the whole physical object */
    double v_max;

    /** external applied space field, values on gauss points, size is number of tetraedrons */
    const std::vector< Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> >& extSpaceField;

    /** list of the Dirichlet indices where (vp,vq) are zero, initialized by constructor */
    std::vector<int> lvd;

    /** absorbing ends of the settings, used for the regions marked as absorbing */
    const AbsorbingEnds &absorb;
    };// end class linAlgebra
#endif
