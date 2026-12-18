// See LICENCE file at project root
#ifndef FROTATIONCELL_HPP
#define FROTATIONCELL_HPP

#include <complex>

/** Coefficient (l,m) of the multipole or local expansions of NV potentials: (re,im) for each of them,
  * stored contiguously to be handled together by the SIMD instructions.
  * The vector types (extension of GCC and Clang) are defined by specializations: GCC 13 ignores the
  * attribute vector_size if it depends on a template parameter.
  */
template <class FReal, int NV> struct FExpansionCoef;

/** one potential */
template <> struct FExpansionCoef<double,1>
    { typedef double type __attribute__((vector_size(2*sizeof(double)))); };

/** two potentials */
template <> struct FExpansionCoef<double,2>
    { typedef double type __attribute__((vector_size(4*sizeof(double)))); };

/** This template class is a cell used for the rotation based kernel
  * The size of the multipole and local vector are based on template parameter P.
  * User should choose this parameter P carefully to match with the P of the kernel.
  *
  * Multipole/Local vectors contain value as:
  * {0,0}{1,0}{1,1}...{P,P-1}{P,P}
  * So the size of such vector is (P+2)*(P+1)/2
  *
  * Because cells may have child that contains only sources or targets (in Tsm system) then it is important
  * to compute only when needed, using containsTargets/containsSources bool.
  *
  * The cell contains the expansions of NV potentials, computed together.
  */
template <class FReal, int P, int NV>
class FRotationCell
{
public:
    /** number of potentials */
    static constexpr int NVALS = NV;

    /** coefficient (l,m) of the expansions of all the potentials */
    using Coef = typename FExpansionCoef<FReal,NV>::type;

protected:
    /** Size of multipole|local vector */
    static const int MultipoleSize = ((P+2)*(P+1))/2;

    /** Multipole vector (static memory) for multipole extension */
    std::array<Coef, MultipoleSize> multipole_exp;

    /** Local vector (static memory) for local extension */
    std::array<Coef, MultipoleSize> local_exp;

    /** Morton index (need by most elements) */
    MortonIndex mortonIndex;

    /** The position */
    std::array<int,3> ind;

    /** Level in tree */
    std::size_t level;

    /** Current type = targets */
    bool containsTargets;

    /** Current type = sources */
    bool containsSources;

public:
    /** default constructor */
    FRotationCell() : mortonIndex(0),containsTargets(false), containsSources(false) {}

    /** Copy constructor is deleted */
    FRotationCell(const FRotationCell& other) = delete;

    /** Copy operator is deleted */
    FRotationCell& operator=(const FRotationCell& other) = delete;

    /** To know if a cell has sources */
    bool hasSrcChild() const { return containsSources; }

    /** To know if a cell has targets */
    bool hasTargetsChild() const { return containsTargets; }

    /** To set cell as sources container */
    void setSrcChildTrue() { containsSources = true; }

    /** To set cell as targets container */
    void setTargetsChildTrue() { containsTargets = true; }

    /** set the level */
    void setLevel(std::size_t inLevel) { this->level = inLevel; }

    /** To get the morton index */
    MortonIndex getMortonIndex() const { return this->mortonIndex; }

    /** To set the morton index */
    void setMortonIndex(const MortonIndex inMortonIndex) { this->mortonIndex = inMortonIndex; }

    /** To get the position */
    const std::array<int,3> & getCoordinate() const { return this->ind; }

    /** To set the position from 3 indices */
    void setCoordinate(const int inX, const int inY, const int inZ) { this->ind = {inX,inY,inZ}; }

    /** Get Multipole array */
    std::array<Coef, MultipoleSize> & getMultipole() { return multipole_exp; }

    const std::array<Coef, MultipoleSize> & getMultipole() const { return multipole_exp; }

    /** Get Local array */
    std::array<Coef, MultipoleSize> & getLocal() { return local_exp; }

    const std::array<Coef, MultipoleSize> & getLocal() const { return local_exp; }

    /** Reset all values to zero */
    void resetToInitialState()
        {
        std::fill_n(multipole_exp.begin(),MultipoleSize, Coef{} );
        std::fill_n(local_exp.begin(),MultipoleSize, Coef{} );
        containsTargets = false;
        containsSources = false;
        }
};

#endif // FROTATIONCELL_HPP
