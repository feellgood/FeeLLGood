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

    /** vector of charges */
    std::vector<FReal> charges;

    /** vector of potentials */
    std::vector<FReal> potentials;

    /** The allocated memory */
    FSize allocatedParticles;

    /** increase positions,charges and potentials size if needed. */
    void increaseSizeIfNeeded(void)
        {
        if( nbParticles >= allocatedParticles )
            {
            // formula has a 1.5 multiplier: it is unoptimized
            allocatedParticles = (std::max(DefaultNbParticles,FSize( FReal(nbParticles+1)*1.5 )) + DefaultNbParticles - 1) & ~(DefaultNbParticles-1);
            positions.resize(allocatedParticles);
            charges.resize(allocatedParticles);
            potentials.resize(allocatedParticles);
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

    /** Push to fill both position and corresponding index, called by FSimpleLeaf
     * Should have a particle position, index and might be followed by charges
     */
    template<typename... Args>
    void push(const Eigen::Vector<FReal,Nodes::DIM>& inParticlePosition, const FSize index, Args&&... args)
        {
        increaseSizeIfNeeded();
        if constexpr (sizeof...(Args) == 1)
            {
            auto tup = std::forward_as_tuple(std::forward<Args>(args)...); // to avoid a copy
            charges[nbParticles] = std::get<0>(tup);
            }
        // insert particle data
        positions[nbParticles] = inParticlePosition;
        // insert attribute data
        nbParticles += 1;
        indexes.push_back(index);
        }
    
    /** setter for the charge */
    inline void setChargeValue(const int idx,const FReal value) {charges[idx] = value;}

    /** getter for the charges */
    inline const std::vector<FReal> & getChargeValues(void) const {return charges;}

    /** getter for the potentials */
    inline std::vector<FReal> & getPotentials(void) { return potentials; }

    inline void setPotentialsToZero(void)
        { std::fill_n(potentials.begin(),nbParticles,0); }

    /** getter for the potential value */
    inline FReal getPotential(const int idx) const {return potentials[idx];}

    /** getter for a reference to the vector of indices */
    const std::vector<FSize>& getIndexes() const { return indexes; }
};

#endif // FP2PPARTICLECONTAINERINDEXED_HPP
