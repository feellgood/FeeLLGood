// See LICENCE file at project root

#ifndef FP2PR_HPP
#define FP2PR_HPP

/**
 * @brief FullRemote template function
 * computes the NV = 1 or 2 potentials of the targets together: each distance is computed once
 */

template <class FReal, class ContainerClass>
static void FullRemote(ContainerClass* const inTargets,
                       const ContainerClass* const inNeighbors[],
                       const FSize limitNeighbors)
    {
    const FSize nbParticlesTargets = inTargets->getNbParticles();
    std::vector<Eigen::Vector<FReal,Nodes::DIM>> const & targets = inTargets->getPositions();

    constexpr int NV = ContainerClass::NVALS;
    static_assert(NV == 1 || NV == 2, "one or two potentials");

    for(FSize idxNeighbors = 0 ; idxNeighbors < limitNeighbors ; ++idxNeighbors)
        {
        if( inNeighbors[idxNeighbors] )
            {
            const FSize nbParticlesSources = inNeighbors[idxNeighbors]->getNbParticles();
            std::vector<Eigen::Vector<FReal,Nodes::DIM>> const & sources = inNeighbors[idxNeighbors]->getPositions();
            if (nbParticlesSources == 0)
                { continue; }

            // raw pointers: the compiler does not vectorize the loop through the Eigen accessors
            // if NV == 1, q1 is not used
            const FReal *const q0 = inNeighbors[idxNeighbors]->getChargeValues(0).data();
            const FReal *const q1 = inNeighbors[idxNeighbors]->getChargeValues(NV-1).data();
            const FReal *const xyz = sources[0].data();

            for(FSize idxTarget = 0 ; idxTarget < nbParticlesTargets ; ++idxTarget)
                {
                const Eigen::Vector<FReal,Nodes::DIM> & target = targets[idxTarget];
                const FReal tx = target.x();
                const FReal ty = target.y();
                const FReal tz = target.z();
                FReal tpo0(0.0), tpo1(0.0);

                #pragma omp simd reduction(+:tpo0,tpo1)
                for(FSize idxSource = 0 ; idxSource < nbParticlesSources ; ++idxSource)
                    {
                    const FReal dx = tx - xyz[3*idxSource];
                    const FReal dy = ty - xyz[3*idxSource + 1];
                    const FReal dz = tz - xyz[3*idxSource + 2];
                    const FReal invR = FReal(1)/std::sqrt(dx*dx + dy*dy + dz*dz);
                    tpo0 += q0[idxSource]*invR;
                    if constexpr (NV == 2) { tpo1 += q1[idxSource]*invR; }
                    }
                inTargets->getPotentials(0)[idxTarget] += tpo0;
                if constexpr (NV == 2) { inTargets->getPotentials(1)[idxTarget] += tpo1; }
                }
            }
        }
    }

#endif // FP2PR_HPP
