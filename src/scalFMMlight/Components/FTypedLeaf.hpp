// See LICENCE file at project root
#ifndef FTYPEDLEAF_HPP
#define FTYPEDLEAF_HPP

#include <eigen3/Eigen/Dense>
#include "../../node.h"
#include "../Kernels/P2P/FP2PParticleContainerIndexed.hpp"

/**
* @author Berenger Bramas (berenger.bramas@inria.fr)
* @class FTypedLeaf
* @brief
* Please read the license
* This class is used to store particles
* Particle type is known by the caller to enable targets/sources difference.
*/
template<class FReal>
class FTypedLeaf
{
    /** The sources container */
    FP2PParticleContainerIndexed<FReal> sources;

    /** The targets container */
    FP2PParticleContainerIndexed<FReal> targets;

public:
    /**
     * To add a new target particle in the leaf
     * @param inParticlePosition the position of the new particle
     * @param idx the particle index
     */
    inline void pushTarget(const Eigen::Vector<FReal,Nodes::DIM>& inParticlePosition, const FSize idx)
        { targets.pushTarget(inParticlePosition,idx); }

    /**
     * To add a new source particle in the leaf
     * @param inParticlePosition the position of the new particle
     * @param idx contains the particle index
     * @param chargeValue the charge value
     */
   inline void pushSource(const Eigen::Vector<FReal,Nodes::DIM>& inParticlePosition, const FSize idx, const FReal chargeValue)
        { sources.pushSource(inParticlePosition,idx,chargeValue); }

   /**
    * To get all the sources in a leaf
    * @return a pointer to the container of source particles */
    FP2PParticleContainerIndexed<FReal>* getSrc() { return &this->sources; }

    /**
    * To get all the target in a leaf
    * @return a pointer to the container of target particles */
    FP2PParticleContainerIndexed<FReal>* getTargets() { return &this->targets; }
};

#endif //FTYPEDLEAF_HPP
