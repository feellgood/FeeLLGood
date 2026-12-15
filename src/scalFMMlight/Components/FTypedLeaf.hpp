// See LICENCE file at project root
#ifndef FTYPEDLEAF_HPP
#define FTYPEDLEAF_HPP

#include <eigen3/Eigen/Dense>
#include "../../node.h"
#include "./FParticleType.hpp"

typedef size_t FSize;

/**
* @author Berenger Bramas (berenger.bramas@inria.fr)
* @class FTypedLeaf
* @brief
* Please read the license
* This class is used to store particles
* Particle type is known by the caller to enable targets/sources difference.
*/
template<class FReal, class ContainerClass>
class FTypedLeaf
{
    /** The sources containers */
    ContainerClass sources;

    /** The targets containers */
    ContainerClass targets;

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
    * @return a pointer to the list of particles that are sources
    */
    ContainerClass* getSrc() { return &this->sources; }

    /**
    * To get all the target in a leaf
    * @return a pointer to the list of particles that are targets
    */
    ContainerClass* getTargets() { return &this->targets; }
};

#endif //FTYPEDLEAF_HPP
