// See LICENCE file at project root
#ifndef FP2PPARTICLECONTAINERINDEXED_HPP
#define FP2PPARTICLECONTAINERINDEXED_HPP

#include <vector>

#include "../../Components/FParticleType.hpp"

typedef size_t FSize;

/** container for indexed particles */
template<class FReal>
class FP2PParticleContainerIndexed
{
protected:
    /** size of a chunck to align memory */
    static const FSize MemoryAlignement = 64;
    static const FSize DefaultNbParticles = FSize(MemoryAlignement/sizeof(FReal));

    /** the indices of the particles */
    std::vector<FSize> indexes;

    /** The number of particles in the container */
    FSize nbParticles;

    /** vector of (X,Y,Z) positions */
    std::vector<Eigen::Vector<FReal,Nodes::DIM>> positions;

    /** charges XOR potentials */
    std::vector<FReal> values;

    /** The allocated memory */
    FSize allocatedParticles;

    /** increase positions,charges and potentials size if needed. */
    void increaseSizeIfNeeded(void)
        {
        if( nbParticles >= allocatedParticles )
            {
            // formula has a 1.5 multiplier: it is unoptimized
            allocatedParticles = (std::max(DefaultNbParticles,FSize( FReal(nbParticles+1)*1.5 )) + DefaultNbParticles - 1) & ~(DefaultNbParticles-1);
            positions.reserve(allocatedParticles);
            values.reserve(allocatedParticles);
            }
        }

public:
    /** Basic contructor */
    FP2PParticleContainerIndexed() : nbParticles(0), allocatedParticles(0) {}
    
    /** constructor copy is deleted */
    FP2PParticleContainerIndexed(FP2PParticleContainerIndexed&) = delete;
    
    /** operator copy is deleted */
    FP2PParticleContainerIndexed& operator=(const FP2PParticleContainerIndexed&) = delete;

    /**
   * @brief getNbParticles
   * @return the number of particles
   */
    FSize getNbParticles() const { return nbParticles; }

    /**
   * @brief getPositions
   * @return a reference to get access to the positions
   */
    std::vector<Eigen::Vector<FReal,Nodes::DIM>> const & getPositions() const {return positions;}

    /** Push to fill both position and corresponding index, called by FTypedLeaf
     * @param inParticlePosition the particle position
     * @param index index of the particle 
     */
    void pushTarget(const Eigen::Vector<FReal,Nodes::DIM>& inParticlePosition, const FSize index)
    {
    increaseSizeIfNeeded();
    positions.push_back(inParticlePosition);
    nbParticles += 1;
    indexes.push_back(index);
    }

    /** Push to fill both position and corresponding index, called by FTypedLeaf
     * @param inParticlePosition the particle position
     * @param index index of the particle 
     * @param chargeValue the source charge value
     */
    void pushSource(const Eigen::Vector<FReal,Nodes::DIM>& inParticlePosition, const FSize index, const FReal chargeValue)
    {
    increaseSizeIfNeeded();
    values.push_back(chargeValue);
    positions.push_back(inParticlePosition);
    nbParticles += 1;
    indexes.push_back(index);
    }

    /** setter for the charge */
    inline void setChargeValue(const int idx,const FReal value) {values[idx] = value;}

    /** getter for the charges */
    inline const std::vector<FReal> & getChargeValues(void) const { return values; }

    /** getter for the potentials */
    inline std::vector<FReal> & getPotentials(void) { return values; }

    inline void setPotentialsToZero(void)
       { std::fill_n(values.begin(),nbParticles,0); }

    /** getter for the potential value */
    inline FReal getPotential(const int idx) const { return values[idx]; }

    /** getter for a reference to the vector of indices */
    const std::vector<FSize>& getIndexes() const { return indexes; }
};

#endif // FP2PPARTICLECONTAINERINDEXED_HPP
