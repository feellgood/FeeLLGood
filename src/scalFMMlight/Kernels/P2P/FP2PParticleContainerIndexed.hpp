// See LICENCE file at project root
#ifndef FP2PPARTICLECONTAINERINDEXED_HPP
#define FP2PPARTICLECONTAINERINDEXED_HPP

#include <vector>

#include "../../Utils/FAlignedMemory.hpp"
#include "../../Components/FParticleType.hpp"

typedef size_t FSize;

const int NbAttributesPerParticle = 2; // 2 = 1 + 1 : 1 for the scalar charges, 1 for the scalar potential

/** container for indexed particles */
template<class FReal>
class FP2PParticleContainerIndexed
{
protected:
    /** size of a chunck to align memory */
    static const FSize MemoryAlignement = 64;

    /** the indices of the particles */
    std::vector<FSize> indexes;

    /** The number of particles in the container */
    FSize nbParticles;

    /** vector of (X,Y,Z) positions */
    std::vector<Eigen::Vector<FReal,Nodes::DIM>> positions;

    /** The attributes of the particles */
    FReal* attributes[NbAttributesPerParticle];

    /** The allocated memory */
    FSize allocatedParticles;

    /** Ending call for pushing the attributes */
    template<int index>
    void addParticleValue(const FSize /*insertPosition*/){}

    /** Recursive template : filling call for each attributes values */
    template<int index, typename... Args>
    void addParticleValue(const FSize insertPosition, const FReal value, Args... args)
        {
        // Compile test to ensure indexing
        static_assert(index < NbAttributesPerParticle, "Index to get attributes is out of scope.");
        // insert the value
        attributes[index][insertPosition] = value;
        // Continue for remaining values
        addParticleValue<index+1>( insertPosition, args...);
        }

    /** increase position size if needed. nbParticles increases by step = 1 while allocatedParticles formula has a 1.5 multiplier: it might be unoptimized */
    void increaseSizeIfNeeded(void)
        {
        static const FSize DefaultNbParticles = FSize(MemoryAlignement/sizeof(FReal));
        if( nbParticles >= allocatedParticles )
            {
            // allocate memory
            allocatedParticles = (std::max(DefaultNbParticles,FSize( FReal(nbParticles+1)*1.5 )) + DefaultNbParticles - 1) & ~(DefaultNbParticles-1);
            positions.resize(allocatedParticles);

            // init with 0
            const size_t allocatedBytes = sizeof(FReal)*NbAttributesPerParticle*allocatedParticles;

            FReal (*newData)[allocatedParticles] = reinterpret_cast<FReal (*)[allocatedParticles]>(FAlignedMemory::AllocateBytes<MemoryAlignement>(allocatedBytes));
            memset( newData, 0, allocatedBytes);
            const char*const toDelete  = reinterpret_cast<const char*> (attributes[0]);
            // copy memory, position components and attributes
            if (nbParticles != 0)
                {
                memcpy(newData[0], attributes[0], sizeof newData[0]);
                memcpy(newData[1], attributes[1], sizeof newData[1]);
                }
            attributes[0] = newData[0];
            attributes[1] = newData[1];
            // delete old
            FAlignedMemory::DeallocBytes<MemoryAlignement>(toDelete);
            }
        }

public:
    /** Basic contructor */
    FP2PParticleContainerIndexed() : nbParticles(0), allocatedParticles(0)
        { memset(attributes, 0, sizeof(attributes[0]) * NbAttributesPerParticle); }
    
    /** constructor copy is deleted */
    FP2PParticleContainerIndexed(FP2PParticleContainerIndexed&) = delete;
    
    /** operator copy is deleted */
    FP2PParticleContainerIndexed& operator=(const FP2PParticleContainerIndexed&) = delete;

    /** Destructor: dealloc the memory using first pointer */
    ~FP2PParticleContainerIndexed()
        { FAlignedMemory::DeallocBytes<MemoryAlignement>(attributes[0]); }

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
     * Should have a particle position, index and followed by attributes
     */
    template<typename... Args>
    void push(const Eigen::Vector<FReal,Nodes::DIM>& inParticlePosition, const FSize index, Args... args)
        {
        increaseSizeIfNeeded();

        // insert particle data
        positions[nbParticles] = inParticlePosition;
        // insert attribute data
        addParticleValue<0>( nbParticles, args...);
        nbParticles += 1;
        indexes.push_back(index);
        }
    
    /** setter for the charge */
    inline void setChargeValue(const int idx,const FReal value) { attributes[0][idx] = value; }

    /** const getter for the charges */
    inline const FReal* getPhysicalValues(void) const { return attributes[0]; }

    /** getter for the potentials */
    inline FReal* getPotentials(void) { return attributes[1]; }

    inline void setPotentialsToZero(void)
        { std::fill_n(attributes[1], nbParticles, 0); }

    /** getter for the potential value */
    inline FReal getPotential(const int idx) const { return attributes[1][idx];}

    /** getter for a reference to the vector of indices */
    const std::vector<FSize>& getIndexes() const { return indexes; }
};

#endif // FP2PPARTICLECONTAINERINDEXED_HPP
