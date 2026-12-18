#ifndef FMM_DEMAG_H
#define FMM_DEMAG_H

/** \file fmm_demag.h
\brief this header is the interface to scalFMMlight. Its purpose is to prepare an octree for the
application of the fast multipole algorithm, and to compute the scalar magnetic potential and the
demagnetizing field.
*/

#include "scalFMMlight/Components/FParticleType.hpp"
#include "scalFMMlight/Components/FTypedLeaf.hpp"
#include "scalFMMlight/Containers/FOctree.hpp"
#include "scalFMMlight/Core/FFmmAlgorithmThreadTsm.hpp"
#include "scalFMMlight/Kernels/P2P/FP2PParticleContainerIndexed.hpp"
#include "scalFMMlight/Kernels/Rotation/FRotationCell.hpp"
#include "scalFMMlight/Kernels/Rotation/FRotationKernel.hpp"

#include <memory>

#include "config.h"
#include "mesh.h"
#include "octree_height.h"

/** \namespace scal_fmm
to grab altogether the templates and functions using scalFMMlight for the computation of the demag field
*/

namespace scal_fmm
    {
const int P = 9;              /**< truncation of the spherical harmonics series */
const int SizeSubLevels = 3;  /**< maximal size of the sub levels */

/** number of potentials computed together by one pass of the FMM: those of u and v, or only the one
of u if FIRST_ORDER=ON */
const int NVALS = FIRST_ORDER ? 1 : 2;

using FReal = double; /**< parameter of scalfmm templates, all computations are made in double
                        precision */

using CellClass = FRotationCell<FReal,P,NVALS>; /**< cell type */

using ContainerClass = FP2PParticleContainerIndexed<FReal,NVALS>; /**< source and target container */

using LeafClass = FTypedLeaf<FReal,ContainerClass>; /**< typed leaf */

using OctreeClass = FOctree<FReal, CellClass, ContainerClass, LeafClass>; /**< the octree */

using KernelClass = FRotationKernel<FReal, CellClass, ContainerClass, P>; /**< the kernel */

using FmmClass = FFmmAlgorithmThreadTsm<OctreeClass, CellClass, ContainerClass, KernelClass, LeafClass>; /**< the fast multipole algorithm */

const double boxWidth = 2.01; /**< bounding box max dimension */

const Eigen::Vector<FReal,Nodes::DIM> boxCenter(0., 0., 0.); /**< center of the bounding box */

/** \class fmm
to initialize a tree and a kernel for the computation of the demagnetizing field, and launch the
computation easily with calc_demag public member
*/
class fmm
    {
public:
    /** constructor, initialize memory for tree, kernel, sources corrections, initialize all sources
     */
    inline fmm(Mesh::mesh &msh /**< [in] */,
               std::vector<Tetra::prm> & prmTet /**< [in] */,
               std::vector<Triangle::prm> & prmTri /**< [in] */,
               const int ScalfmmNbThreads /**< [in] */)
        : prmTetra(prmTet), prmTriangle(prmTri), norm(2. / msh.l.maxCoeff()),
          nbLevels(octreeHeight(particlePositions(msh), boxWidth)),
          tree(nbLevels, std::min(SizeSubLevels, nbLevels - 1), boxWidth, boxCenter),
          kernels(nbLevels, boxWidth, boxCenter)
        {
        omp_set_num_threads(ScalfmmNbThreads);

        FSize idxPart = 0;
        for (idxPart = 0; idxPart < (FSize)msh.magNode.size(); ++idxPart)
            {
            if (msh.magNode[idxPart])
                {
                const Eigen::Vector3d pTarget = norm*(msh.getNode_p(idxPart) - msh.c);
                tree.insert(pTarget, FParticleType::FParticleTypeTarget, idxPart);
                }
            }

        insertCharges<Tetra::Tet, Tetra::NPI>(msh.tet, msh.magTet, idxPart, msh.c);
        insertCharges<Triangle::Tri, Triangle::NPI>(msh.tri, msh.magTri, idxPart, msh.c);

        for (int v = 0; v < NVALS; v++)
            {
            srcDen[v].resize( msh.magTri.size()*Triangle::NPI + msh.magTet.size()*Tetra::NPI );
            corr[v].resize(msh.magNode.size());
            }
        triCorr.resize(msh.magTri.size());

        tree.forEachLeaf([this](LeafClass *leaf) { leaves.push_back(leaf); });
        tree.forEachCell([this](CellClass *cell) { cells.push_back(cell); });

        // after omp_set_num_threads(): it copies the kernel for each thread
        algo = std::make_unique<FmmClass>(&tree, &kernels);
        }

    /**
    Compute the demagnetizing field. Include the second order corrections if FIRST_ORDER=OFF
    (which is the default).
    */
    void calc_demag(Mesh::mesh &msh /**< [in] */)
        {
        calc_charges(Nodes::get_u<Nodes::NEXT>, msh, 0);
        if constexpr (NVALS == 2)
            { calc_charges(Nodes::get_v<Nodes::NEXT>, msh, 1); }
        demag(msh);
        }

    /** height of the octree */
    int getNbLevels(void) const { return nbLevels; }

    /** corrections associated to the nodes, contributions only due to the triangles, for each
    potential */
    std::array<std::vector<double>,NVALS> corr;

    /** all volume region parameters for the tetraedrons */
    const std::vector<Tetra::prm> &prmTetra;

    /** all surface region parameters for the triangles */
    const std::vector<Triangle::prm> &prmTriangle;

private:
    /** sources: both surface and volume charges, for each potential */
    std::array<std::vector<double>,NVALS> srcDen;

    /** contributions of the magnetic triangles to corr */
    std::vector<Eigen::Matrix<double,Triangle::N,1>> triCorr;

    /** normalization coefficient */
    const double norm;

    /** height of the octree, adapted to the particles (see octree_height.h) */
    const int nbLevels;

    /** tree initialized by constructor */
    OctreeClass tree;

    /** all the leaves of the tree, for the parallel loops */
    std::vector<LeafClass *> leaves;

    /** all the cells of the tree, for the parallel loops */
    std::vector<CellClass *> cells;

    /** kernel initialized by constructor */
    KernelClass kernels;

    /** FMM algorithm, built once by the constructor */
    std::unique_ptr<FmmClass> algo;

    /** normalized positions of all the particles to insert in the tree: magnetic nodes (targets),
    Gauss points of the magnetic tetrahedrons and triangles (sources) */
    std::vector<Eigen::Vector3d> particlePositions(const Mesh::mesh &msh) const
        {
        std::vector<Eigen::Vector3d> pos;
        pos.reserve(msh.magNode.size() + msh.magTet.size() * Tetra::NPI
                    + msh.magTri.size() * Triangle::NPI);
        for (size_t i = 0; i < msh.magNode.size(); i++)
            {
            if (msh.magNode[i])
                { pos.push_back(norm * (msh.getNode_p(i) - msh.c)); }
            }
        for (const int idx : msh.magTet)
            {
            Eigen::Matrix<double, Nodes::DIM, Tetra::NPI> gauss = msh.tet[idx].getPtGauss();
            for (int j = 0; j < Tetra::NPI; j++)
                { pos.push_back(norm * (gauss.col(j) - msh.c)); }
            }
        for (const int idx : msh.magTri)
            {
            Eigen::Matrix<double, Nodes::DIM, Triangle::NPI> gauss = msh.tri[idx].getPtGauss();
            for (int j = 0; j < Triangle::NPI; j++)
                { pos.push_back(norm * (gauss.col(j) - msh.c)); }
            }
        return pos;
        }

    /**
    function template to insert volume or surface charges in tree for demag computation. class T is
    Tet or Tri, it must have getPtGauss() method to get the Gauss points, second template parameter 
    is NPI of the namespace containing class T.
    idxContainer is the list of indices of the magnetic T elements stored in container.
    */
    template<class T, const int NPI>
    void insertCharges(const std::vector<T> &container, const std::vector<int> &idxContainer,
                       FSize &idx, const Eigen::Ref<const Eigen::Vector3d> c)
        {
        std::for_each(idxContainer.begin(), idxContainer.end(),
                      [this,&container, c, &idx](const int idxElem)
                      {
                      const T &elem = container[idxElem];
                      Eigen::Matrix<double,Nodes::DIM,NPI> gauss = elem.getPtGauss();

                      for (int j = 0; j < NPI; j++, idx++)
                          {
                          const Eigen::Vector<FReal,Nodes::DIM> pt = norm*(gauss.col(j) - c);
                          tree.insert(pt, FParticleType::FParticleTypeSource, idx, 0.0);
                          }
                      });
        }

    /** computes all charges from tetraedrons and triangles for the demag field to feed a tree in the
     * fast multipole algo (scalfmm), and the corrections of the nodes. They are stored in srcDen[v]
     * and corr[v]: (getter = u, v = 0) or (getter = v, v = 1)
     */
    void calc_charges(const std::function<const Eigen::Vector3d(const Nodes::Node&)>& getter,
            Mesh::mesh &msh, const int v)
        {
        const size_t nbTet = msh.magTet.size();
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < nbTet; k++)
            {
            const Tetra::Tet &t = msh.tet[msh.magTet[k]];
            Eigen::Map<Eigen::Matrix<double,Tetra::NPI,1>> result(&srcDen[v][k * Tetra::NPI]);
            result = t.charges(prmTetra[t.idxPrm].Ms, getter);
            }

        const size_t nbTri = msh.magTri.size();
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < nbTri; k++)
            {
            const Triangle::Tri &f = msh.tri[msh.magTri[k]];
            const Eigen::Matrix<double,Triangle::NPI,1> result = f.charges(f.dMs, getter);
            for (int i = 0; i < Triangle::NPI; i++)
                { srcDen[v][nbTet * Tetra::NPI + k * Triangle::NPI + i] = result(i); }
            triCorr[k] = f.correctionCharges(getter, result);
            }

        // sequential: a node belongs to several triangles
        std::fill(corr[v].begin(), corr[v].end(), 0);
        for (size_t k = 0; k < nbTri; k++)
            {
            const Triangle::Tri &f = msh.tri[msh.magTri[k]];
            for (int i = 0; i < Triangle::N; i++)
                { corr[v][f.ind[i]] += triCorr[k](i); }
            }
        }

    /**
    computes the potentials phi and phi_v (only phi if FIRST_ORDER=ON) in a single pass of the FMM,
    from the charges and the corrections prepared by calc_charges
    */
    void demag(Mesh::mesh &msh)
        {
        const size_t nbMagNodes = msh.magNode.size();
        // reset target potentials to zero and set source charges
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < leaves.size(); k++)
            {
            ContainerClass *sources = leaves[k]->getSrc();
            const int nbParticlesInLeaf = sources->getNbParticles();
            const auto &indexes = sources->getIndexes();
            for (int idxPart = 0; idxPart < nbParticlesInLeaf; ++idxPart)
                {
                for (int v = 0; v < NVALS; v++)
                    { sources->setChargeValue(v, idxPart, srcDen[v][indexes[idxPart] - nbMagNodes]); }
                }
            leaves[k]->getTargets()->setPotentialsToZero();
            }

        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < cells.size(); k++)
            { cells[k]->resetToInitialState(); }

        algo->execute();

        // get potential values and set the values to to the nodes with a correction
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < leaves.size(); k++)
            {
            const ContainerClass *targets = leaves[k]->getTargets();
            const int nbParticlesInLeaf = targets->getNbParticles();
            const auto &indexes = targets->getIndexes();
            for (int idxPart = 0; idxPart < nbParticlesInLeaf; ++idxPart)
                {
                const int indexPartOrig = indexes[idxPart];
                for (int v = 0; v < NVALS; v++)
                    {
                    msh.set(indexPartOrig, (v == 0) ? Nodes::set_phi : Nodes::set_phiv,
                            (targets->getPotential(v, idxPart) * norm + corr[v][indexPartOrig])
                                    / (4 * M_PI));
                    }
                }
            }
        }
    };  // end class fmm

    }  // namespace scal_fmm
#endif
