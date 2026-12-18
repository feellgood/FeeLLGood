// See LICENCE file at project root
#ifndef FP2PPARTICLECONTAINERINDEXED_HPP
#define FP2PPARTICLECONTAINERINDEXED_HPP

#include <algorithm>
#include <array>
#include <vector>

typedef size_t FSize;

/** container for indexed particles, with NV charges or potentials per particle */
template<class FReal, int NV>
class FP2PParticleContainerIndexed
{
protected:
    /** size of a chunck to align memory */
    static constexpr FSize MemoryAlignement = 64;
    static constexpr FSize DefaultNbParticles = FSize(MemoryAlignement/sizeof(FReal));

    /** the indices of the particles */
    std::vector<FSize> indexes;

    /** The number of particles in the container */
    FSize nbParticles;

    /** vector of (X,Y,Z) positions */
    std::vector<Eigen::Vector<FReal,Nodes::DIM>> positions;

    /** charges XOR potentials, for each of the NV potentials */
    std::array<std::vector<FReal>,NV> values;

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
            for(auto &val : values) { val.reserve(allocatedParticles); }
            }
        }

public:
    /** number of charges or potentials per particle */
    static constexpr int NVALS = NV;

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
    for(auto &val : values) { val.push_back(0); }
    positions.push_back(inParticlePosition);
    nbParticles += 1;
    indexes.push_back(index);
    }

    /** Push to fill both position and corresponding index, called by FTypedLeaf
     * @param inParticlePosition the particle position
     * @param index index of the particle 
     * @param chargeValue the source charge value, the same for the NV potentials
     */
    void pushSource(const Eigen::Vector<FReal,Nodes::DIM>& inParticlePosition, const FSize index, const FReal chargeValue)
    {
    increaseSizeIfNeeded();
    for(auto &val : values) { val.push_back(chargeValue); }
    positions.push_back(inParticlePosition);
    nbParticles += 1;
    indexes.push_back(index);
    }

    /** setter for the charge of particle idx, for potential v */
    inline void setChargeValue(const int v, const int idx, const FReal value) { values[v][idx] = value; }

    /** getter for the charges, for potential v */
    inline const std::vector<FReal> & getChargeValues(const int v) const { return values[v]; }

    /** getter for the potentials v */
    inline std::vector<FReal> & getPotentials(const int v) { return values[v]; }

    inline void setPotentialsToZero(void)
       { for(auto &val : values) { std::fill(val.begin(),val.end(),0); } }

    /** getter for the value of potential v for particle idx */
    inline FReal getPotential(const int v, const int idx) const { return values[v][idx]; }

    /** getter for a reference to the vector of indices */
    const std::vector<FSize>& getIndexes() const { return indexes; }
};

#endif // FP2PPARTICLECONTAINERINDEXED_HPP
