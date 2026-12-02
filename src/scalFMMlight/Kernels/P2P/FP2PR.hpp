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

    FReal*const targetsPotentials = inTargets->getPotentials();

    for(FSize idxNeighbors = 0 ; idxNeighbors < limitNeighbors ; ++idxNeighbors)
        {
        if( inNeighbors[idxNeighbors] )
            {
            const FSize nbParticlesSources = inNeighbors[idxNeighbors]->getNbParticles();
            const FReal*const sourcesPhysicalValues = (const FReal*)inNeighbors[idxNeighbors]->getPhysicalValues();
            std::vector<Eigen::Vector<FReal,Nodes::DIM>> const & sources = inNeighbors[idxNeighbors]->getPositions();

            for(FSize idxTarget = 0 ; idxTarget < nbParticlesTargets ; ++idxTarget)
                {
                const Eigen::Vector<FReal,Nodes::DIM> & target = targets[idxTarget];
                FReal tpo(0.0);

                for(FSize idxSource = 0 ; idxSource < nbParticlesSources ; ++idxSource)
                    {
                    const FReal ds = (target - sources[idxSource]).norm();
                    tpo += sourcesPhysicalValues[idxSource]/ds;
                    }
                targetsPotentials[idxTarget] += tpo;
                }
            }
        }
    }

#endif // FP2PR_HPP
