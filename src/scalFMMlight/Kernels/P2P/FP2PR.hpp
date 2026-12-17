// See LICENCE file at project root

#ifndef FP2PR_HPP
#define FP2PR_HPP

/**
 * @brief FullRemote template function
 */

template <class FReal, class ContainerClass>
static void FullRemote(ContainerClass* const inTargets,
                       const ContainerClass* const inNeighbors[],
                       const FSize limitNeighbors)
    {
    const FSize nbParticlesTargets = inTargets->getNbParticles();
    std::vector<Eigen::Vector<FReal,Nodes::DIM>> const & targets = inTargets->getPositions();

    std::vector<FReal> & targetsPotentials = inTargets->getPotentials();

    for(FSize idxNeighbors = 0 ; idxNeighbors < limitNeighbors ; ++idxNeighbors)
        {
        if( inNeighbors[idxNeighbors] )
            {
            const FSize nbParticlesSources = inNeighbors[idxNeighbors]->getNbParticles();
            const std::vector<FReal> & sourcesChargeValues = inNeighbors[idxNeighbors]->getChargeValues();
            std::vector<Eigen::Vector<FReal,Nodes::DIM>> const & sources = inNeighbors[idxNeighbors]->getPositions();
            if (nbParticlesSources == 0)
                { continue; }

            // raw pointers: the compiler does not vectorize the loop through the Eigen accessors
            const FReal *const charges = sourcesChargeValues.data();
            const FReal *const xyz = sources[0].data();

            for(FSize idxTarget = 0 ; idxTarget < nbParticlesTargets ; ++idxTarget)
                {
                const Eigen::Vector<FReal,Nodes::DIM> & target = targets[idxTarget];
                const FReal tx = target.x();
                const FReal ty = target.y();
                const FReal tz = target.z();
                FReal tpo(0.0);

                #pragma omp simd reduction(+:tpo)
                for(FSize idxSource = 0 ; idxSource < nbParticlesSources ; ++idxSource)
                    {
                    const FReal dx = tx - xyz[3*idxSource];
                    const FReal dy = ty - xyz[3*idxSource + 1];
                    const FReal dz = tz - xyz[3*idxSource + 2];
                    tpo += charges[idxSource]/std::sqrt(dx*dx + dy*dy + dz*dz);
                    }
                targetsPotentials[idxTarget] += tpo;
                }
            }
        }
    }

#endif // FP2PR_HPP
