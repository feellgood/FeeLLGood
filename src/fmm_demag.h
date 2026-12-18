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

using FReal = double; /**< parameter of scalfmm templates, all computations are made in double
                        precision */

using CellClass = FRotationCell<FReal,P>; /**< cell type */

using ContainerClass = FP2PParticleContainerIndexed<FReal>; /**< source and target container */

using LeafClass = FTypedLeaf<FReal>; /**< typed leaf */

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

        srcDen_tet.resize(msh.magTet.size());
        srcDen_tri.resize(msh.magTri.size());
        
        corr.resize(msh.magNode.size());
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
        demag(Nodes::get_u<Nodes::NEXT>, Nodes::set_phi, msh);
        if (!FIRST_ORDER)
            { demag(Nodes::get_v<Nodes::NEXT>, Nodes::set_phiv, msh); }
        }

    /** height of the octree */
    int getNbLevels(void) const { return nbLevels; }

    /** corrections associated to the nodes, contributions only due to the triangles */
    std::vector<double> corr;

    /** all volume region parameters for the tetraedrons */
    const std::vector<Tetra::prm> &prmTetra;

    /** all surface region parameters for the triangles */
    const std::vector<Triangle::prm> &prmTriangle;

private:
    /** sources: volume charges */
    std::vector<Eigen::Matrix<double,Tetra::NPI,1>> srcDen_tet;

    /** sources: surface charges */
    std::vector<Eigen::Matrix<double,Triangle::NPI,1>> srcDen_tri;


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
     * fast multipole algo (scalfmm)
     */
    void calc_charges(const std::function<const Eigen::Vector3d(const Nodes::Node&)>& getter,
            Mesh::mesh &msh)
        {
        std::transform(std::execution::par,msh.magTet.begin(),msh.magTet.end(),srcDen_tet.begin(),[this,&msh,&getter](const int idx) 
            {
            const Tetra::Tet &t = msh.tet[idx];
            return t.charges(prmTetra[t.idxPrm].Ms, getter); 
            });

        std::transform(std::execution::par,msh.magTri.begin(),msh.magTri.end(),srcDen_tri.begin(),[this,&msh,&getter](const int idx) 
            {
            const Triangle::Tri &f = msh.tri[idx];
            return f.charges(f.dMs, getter); 
            });

        std::transform(std::execution::par,msh.magTri.begin(),msh.magTri.end(),triCorr.begin(),[this,&msh,&getter](const int idx) 
            {
            const Triangle::Tri &f = msh.tri[idx];
            return f.correctionCharges(getter,f.charges(f.dMs, getter)); 
            });

        const size_t nbTri = msh.magTri.size();
        // sequential: a node belongs to several triangles
        std::fill(corr.begin(), corr.end(), 0);
        for (size_t k = 0; k < nbTri; k++)
            {
            const Triangle::Tri &f = msh.tri[msh.magTri[k]];
            for (int i = 0; i < Triangle::N; i++)
                { corr[f.ind[i]] += triCorr[k](i); }
            }
        }

    /** return charge value from global index k */
    double getSrcDen(Mesh::mesh &msh, const int k) const
        {
        double val;
        const int nbTet = msh.magTet.size();
        if (k < nbTet * Tetra::NPI)
            {
            const int a = k / Tetra::NPI;
            const int b = k % Tetra::NPI;
            val = srcDen_tet[a][b];
            }
        else
            {
            int kbis = k - nbTet * Tetra::NPI;
            const int a = kbis / Triangle::NPI;
            const int b = kbis % Triangle::NPI;
            val = srcDen_tri[a][b];
            }
        return val;
        }

    /**
    computes the demag field, with (getter  = u,setter = phi) or (getter = v,setter = phi_v)
    */
    void demag(const std::function<const Eigen::Vector3d(const Nodes::Node&)>& getter,
               const std::function<void(Nodes::Node &, const double)>& setter, Mesh::mesh &msh)
        {
        calc_charges(getter, msh);
        const size_t nbMagNodes = msh.magNode.size();
        
        // reset target potentials to zero and set source charges
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < leaves.size(); k++)
            {
            ContainerClass *sources = leaves[k]->getSrc();
            const int nbParticlesInLeaf = sources->getNbParticles();
            const auto &indexes = sources->getIndexes();
            for (int idxPart = 0; idxPart < nbParticlesInLeaf; ++idxPart)
                { sources->setChargeValue(idxPart, getSrcDen(msh, indexes[idxPart] - nbMagNodes)); }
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
                msh.set(indexPartOrig, setter,
                        (targets->getPotential(idxPart) * norm + corr[indexPartOrig]) / (4 * M_PI));
                }
            }
        }
    };  // end class fmm

    }  // namespace scal_fmm
#endif
