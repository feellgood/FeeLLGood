#include "chronometer.h"
#include "linear_algebra.h"

#include "algebra/bicg.h"
#include "algebra/block_precond.h"

bool LinAlgebra::solve(const timing &t_prm)
    {
    chronometer counter(2);
    iter.reset();

    K.clear();
    std::for_each(EXEC_POL, msh->magTet.begin(), msh->magTet.end(),
                  [this](const int idx)
                      {
                      Tetra::Tet &my_elem = msh->tet[idx];
                      buildMat<Tetra::N>(my_elem.ind, my_elem.Kp);
                      });

    if (verbose)
        {
        std::cout << "matrix assembly done in " << counter.millis() << "\n";
        counter.reset();
        }

    std::fill(L_rhs.begin(), L_rhs.end(), 0);
    for (const int idx : msh->magTet)
        {
        Tetra::Tet &my_elem = msh->tet[idx];
        double *data_start = my_elem.Lp.data();
        double *data_end = data_start + 2 * Tetra::N;
        std::vector<double> Le(data_start, data_end);
        buildVect<Tetra::N>(my_elem.ind, Le);
        }

    /* RHS forced to zero outside mag material defined by mask, corresponding K diagonal
     * coefficients set to 1  */
    algebra::applyMask(lvd, L_rhs);
    for (const int i : lvd)
        { K.set(i, i, 1.0); }
    if (verbose)
        {
        std::cout << "matrix assembly done in " << counter.millis() << "\n";
        counter.reset();
        }
    /*
     *bicg with Dirichlet boundary conditions is used to mask non-magnetic mesh regions, the
     Dirichlet values are zeros. The preconditioner is the inverse of the 2x2 block of each node:
     the diagonal of K only holds the precession term, the damping and exchange ones are
     off-diagonal.
     * */
    buildInitGuess(Xw);
    const std::vector<double> xd(Xw.size(), 0.0);
    const algebra::BlockDiagPrecond<DIM_PB_MAG> precond(K, NOD, lvd);
    algebra::bicg_dir_prec(iter, K, Xw, L_rhs, xd, lvd,
                           [&precond](const std::vector<double> &p, std::vector<double> &phat)
                           { precond.apply(p, phat); });

    if ((iter.status == algebra::ITER_OVERFLOW)
            || (iter.status == algebra::CANNOT_CONVERGE)
            || (iter.get_res() > iter.resmax))
        {
        if (verbose)
            { std::cout << "solver: " << iter.infos() << "\n"; }
        return true;
        }

    if (verbose)
        { std::cout << "solver: " << iter.infos() <<  " in " << counter.millis() << "\n"; }

    double v2max(0.0);
    const double dt = t_prm.get_dt();
    for (int i = 0; i < NOD; i++)
        {
        if (msh->magNode[i])
            {
            double vp = Xw[2*i  ];
            double vq = Xw[2*i+1];
            double v2 = Nodes::sq(vp) + Nodes::sq(vq);
            if (v2 > v2max)
                { v2max = v2; }
            msh->updateNode(i, vp, vq, dt);
            }
        }
    v_max = sqrt(v2max);
    return false;
    }
