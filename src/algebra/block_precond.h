#ifndef BLOCK_PRECOND_H
#define BLOCK_PRECOND_H

#include <algorithm>
#include <atomic>
#include <execution>
#include <stdexcept>
#include <vector>

#include <eigen3/Eigen/Dense>

#include "sparseMat.h"

namespace algebra
{
/** \class BlockDiagPrecond
block diagonal preconditioner: inverse of the BS x BS diagonal block of each node, for a system
whose unknowns are numbered node by node (unknown BS*i + d is the component d of the node i).
It captures the coupling between the components of a node, which the diagonal preconditioner misses:
- spin diffusion problem (BS = 3): relaxation and precession s x u;
- LLG (BS = 2): precession, damping and exchange, in the tangent plane of the node.
The rows and columns of the Dirichlet components are replaced by the identity before inversion, so
that the preconditioner does not mix the imposed components with the free ones.
*/
template <int BS>
class BlockDiagPrecond
    {
public:
    /** computes the inverse of the diagonal block of each node of A; ld: indices of the Dirichlet
     * components */
    BlockDiagPrecond(const SparseMatrix &A, const int nbBlocks, const std::vector<int> &ld)
        : inv(nbBlocks)
        {
        std::vector<char> dir(BS * nbBlocks, 0);
        for (const int i : ld)
            { dir[i] = 1; }
        // an exception thrown inside a parallel algorithm would terminate the program
        std::atomic<bool> singular(false);
        std::for_each(EXEC_POL, inv.begin(), inv.end(), [&](Block &inv_n)
            {
            const int n = &inv_n - inv.data();
            Block a;
            for (int r = 0; r < BS; r++)
                for (int c = 0; c < BS; c++)
                    {
                    const int I = BS * n + r, J = BS * n + c;
                    a(r, c) = (dir[I] || dir[J]) ? (r == c ? 1.0 : 0.0) : A(I, J);
                    }
            if (a.determinant() == 0.0)
                { singular = true; }
            else
                { inv_n = a.inverse(); }
            });
        if (singular)
            { throw std::runtime_error("BlockDiagPrecond: singular diagonal block"); }
        }

    /** y = M x, M being the block diagonal preconditioner */
    void apply(const std::vector<double> &x, std::vector<double> &y) const
        {
        std::for_each(EXEC_POL, inv.begin(), inv.end(), [&](const Block &inv_n)
            {
            const size_t n = &inv_n - inv.data();
            Eigen::Map<const Eigen::Matrix<double, BS, 1>> xb(&x[BS * n]);
            Eigen::Map<Eigen::Matrix<double, BS, 1>> yb(&y[BS * n]);
            yb = inv_n * xb;
            });
        }

private:
    /** diagonal block of a node */
    using Block = Eigen::Matrix<double, BS, BS>;

    /** inverses of the diagonal blocks */
    std::vector<Block> inv;
    };

}  // namespace algebra
#endif
