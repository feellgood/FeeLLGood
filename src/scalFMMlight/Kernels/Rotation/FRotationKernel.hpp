// See LICENCE file at project root
#ifndef FROTATIONKERNEL_HPP
#define FROTATIONKERNEL_HPP

#include <complex>

#include "../P2P/FP2PR.hpp"

/** This is a recursion to get the minimal size of the matrix dlmk */
template<int N> struct NumberOfValuesInDlmk
    { enum {Value = (N*2+1)*(N*2+1) + NumberOfValuesInDlmk<N - 1>::Value}; };

/** matrix dlmk size template end recursion */
template<> struct NumberOfValuesInDlmk<0>
    { enum {Value = 1}; };

/**
* @author Berenger Bramas (berenger.bramas@inria.fr)
* @class FRotationKernel
* @brief
*
* This kernels is a complete rotation based kernel using spherical harmonics.
*
* Here is the optimizated kernel, please refer to FRotationOriginalKernel
* to see the non optimized easy to understand kernel.
*/
template<class FReal, class CellClass, class ContainerClass, int P>
class FRotationKernel
{
    using DLMK = FReal[P+1][2*P+1][2*P+1];

    /** Size of the data array computed using a suite relation */
    static const int SizeArray = ((P+2)*(P+1))/2;

    /** copy all value from one vector to the other */
    void copyall(std::complex<FReal>* dest, const std::complex<FReal>* source, int nbElements)
        { for(; 0 < nbElements ; --nbElements) { (*dest++) = (*source++); } }

    /** number of potentials computed together */
    static constexpr int NV = CellClass::NVALS;
    static_assert(NV == 1 || NV == 2, "one or two potentials");

    /** coefficient (l,m) of the expansions: (re,im) for each potential */
    using Coef = typename CellClass::Coef;

    /** multipole or local expansions of all the potentials */
    using Expansion = std::array<Coef,SizeArray>;

    /** c = (re,im) for each potential. The result is not returned by value: GCC would warn (-Wpsabi)
      * when AVX is not enabled.
      */
    static inline void setPairs(Coef &c, const FReal re, const FReal im)
        {
        if constexpr (NV == 1) { c = Coef{re,im}; }
        else { c = Coef{re,im,re,im}; }
        }

    /** c *= z, complex product for each potential */
    static inline void mulComplex(Coef &c, const std::complex<FReal> &z)
        {
        Coef swapped, zi;
        if constexpr (NV == 1) { swapped = Coef{c[1],c[0]}; }
        else { swapped = Coef{c[1],c[0],c[3],c[2]}; }
        setPairs(zi,-z.imag(),z.imag());
        c = z.real()*c + zi*swapped;
        }

    /** component to component addition */
    void addall(Expansion & dest, Expansion const & source) const
        { for(int i=0;i<SizeArray;i++) dest[i] += source[i]; }

    // Object attributes
    /** the box width at leaf level */
    const FReal boxWidth;

    /** The height of the tree */
    const int treeHeight;

    /** width of box at leaf level */
    const FReal widthAtLeafLevel;

    /** width of box at leaf level div 2 */
    const FReal widthAtLeafLevelDiv2;

    /** position of the box corner */
    const Eigen::Vector<FReal,Nodes::DIM> boxCorner;

    /** This contains the factorial until 2*P+1 */
    FReal factorials[2*P + 1];

    ///////////// Translation /////////////////////////////
    /** precalculated values for M2M translation */
    std::vector<std::array<FReal,P+1>> M2MTranslationCoef;
    /** precalculated values for M2L translation */
    std::vector<std::array< std::array<FReal,P+1>,343>> M2LTranslationCoef;
    /** precalculated values for L2L translation */
    std::vector<std::array<FReal,P+1>> L2LTranslationCoef;

    ///////////// Rotation    /////////////////////////////
    /** vector for the rotation around z for the M2M (multipole) */
    std::complex<FReal> rotationExpMinusImPhi[8][SizeArray];

    /**vector for the rotation around z for the L2L (taylor) */
    std::complex<FReal> rotationExpImPhi[8][SizeArray];

    /** vector for the rotation around z for the M2L (multipole) */
    std::complex<FReal> rotationM2LExpMinusImPhi[343][SizeArray];

    /** vector for the rotation around z for the M2L (taylor) */
    std::complex<FReal> rotationM2LExpImPhi[343][SizeArray];

    ///////////// Rotation    /////////////////////////////
    /** size of the \f$ d_{l,m,k} \f$ matrix */
    static const int SizeDlmkMatrix = NumberOfValuesInDlmk<P>::Value;
    /** d_lmk for Multipole rotation */
    FReal DlmkCoefOTheta[8][SizeDlmkMatrix];
    /** d_lmk for Multipole reverse rotation */
    FReal DlmkCoefOMinusTheta[8][SizeDlmkMatrix];
    /** d_lmk for Local rotation */
    FReal DlmkCoefMTheta[8][SizeDlmkMatrix];
    /** d_lmk for Local reverse rotation */
    FReal DlmkCoefMMinusTheta[8][SizeDlmkMatrix];
    /** d_lmk for Multipole rotation */
    FReal DlmkCoefM2LOTheta[343][SizeDlmkMatrix];
    /** d_lmk for Local reverse rotation */
    FReal DlmkCoefM2LMMinusTheta[343][SizeDlmkMatrix];

    /** Compute the factorial from 0 to P*2
      * The data is accessible in factorials array: factorials[n] = n! with n <= 2*P
      */
    void precomputeFactorials()
        {
        factorials[0] = 1;
        FReal fidx = 1;
        for(int idx = 1 ; idx <= (2*P) ; ++idx, ++fidx)
            { factorials[idx] = fidx * factorials[idx-1]; }
        }

    // Precomputations

    /** This function precompute the translation coef.
      * Translation are independant of the angle between both cells.
      * So in M2M/L2L the translation is the same for all children.
      * In M2L the translation depend on the distance between the
      * source and the target (so a few number of possibilities exist).
      * The number of possible translation depend on the tree height,
      * so memory is allocated dynamically with a smart pointer to share datas between threads.
      */
    void precomputeTranslationCoef()
        {
            {// M2M & L2L
            // widthAtLevel represents half of the size of a box
            FReal widthAtLevel = boxWidth/4;
            // we go from the root to the leaf-1
            for( int idxLevel = 0 ; idxLevel < treeHeight - 1 ; ++idxLevel)
                {
                // b is the parent-child distance = norm( vec(widthAtLevel,widthAtLevel,widthAtLevel))
                const FReal b = sqrt(widthAtLevel*widthAtLevel*3);
                // we compute b^idx iteratively
                FReal bPowIdx = 1.0;
                // we compute -1^idx iteratively
                FReal minus_1_pow_idx = 1.0;
                for(int idx = 0 ; idx <= P ; ++idx)
                    {
                    // coef m2m = (-b)^j/j!
                    M2MTranslationCoef[idxLevel][idx] = minus_1_pow_idx * bPowIdx / factorials[idx];
                    // coef l2l = b^j/j!
                    L2LTranslationCoef[idxLevel][idx] = bPowIdx / factorials[idx];
                    // increase
                    bPowIdx *= b;
                    minus_1_pow_idx = -minus_1_pow_idx;
                    }
                // divide by two per level
                widthAtLevel /= 2;
                }
            }
        
            {// M2L
            // This is the width of a box at each level
            FReal boxWidthAtLevel = widthAtLeafLevel;
            // from leaf level to the root
            for(int idxLevel = treeHeight-1 ; idxLevel > 0 ; --idxLevel)
                {
                // we compute all possibilities
                for(int idxX = -3 ; idxX <= 3 ; ++idxX )
                    {
                    for(int idxY = -3 ; idxY <= 3 ; ++idxY )
                        {
                        for(int idxZ = -3 ; idxZ <= 3 ; ++idxZ )
                            {
                            // if this is not a neighbour
                            if( idxX < -1 || 1 < idxX || idxY < -1 || 1 < idxY || idxZ < -1 || 1 < idxZ )
                                {
                                // this is the position in the index system from 0 to 343
                                const int position = ((( (idxX+3) * 7) + (idxY+3))) * 7 + idxZ + 3;
                                // b is the distance between the two cells
                                const FReal b = sqrt(FReal(idxX*idxX + idxY*idxY + idxZ*idxZ))*boxWidthAtLevel;
                                // compute b^idx+1 iteratively
                                FReal bPowIdx1 = b;
                                for(int idx = 0 ; idx <= P ; ++idx)
                                    {
                                    // factorials[j+l] / FMath::pow(b,j+l+1)
                                    M2LTranslationCoef[idxLevel][position][idx] = factorials[idx] / bPowIdx1;
                                    bPowIdx1 *= b;
                                    }
                                }
                            }
                        }
                    }
                boxWidthAtLevel *= FReal(2.0);// multiply per two at each level
                }
            }
        }

    /** Precomputation rotation vector (all in one function)
      * First we compute the d_lmk needed, then vectors for M2M/L2L and finally vectors for M2L
      * The following comments include formula taken from the original vectors
      * This function rotate a multipole vector by an angle azimuth \f$ \phi \f$
      * The formula used is present in several papers, but we refer to
      * Implementation of rotation-based operators for Fast Multipole Method in X10
      * At page 5 .1
      \f[
      O_{l,m}( \alpha, \beta + \phi ) = e^{-i \phi m} O_{l,m}( \alpha, \beta )
      \f]
      * The computation is simply a multiplication per a complex number \f$ e^{-i \phi m} \f$
      * Phi should be in [0,2pi]
      *
      * This function rotate a local vector by an angle azimuth phi
      * The formula used is present in several paper, but we refer to
      * Implementation of rotation-based operators for Fast Multipole Method in X10
      * At page 5 .1
      \f[
      M_{l,m}( \alpha, \beta + \phi ) = e^{i \phi m} M_{l,m}( \alpha, \beta )
      \f]
      * The computation is simply a multiplication per a complex number \f$ e^{i \phi m} \f$
      * Phi should be in [0,2pi]
      *
      * This function rotate a multipole vector by an angle inclination \f$ \theta \f$
      * The formula used is present in several paper, but we refer to
      * Implementation of rotation-based operators for Fast Multipole Method in X10
      * At page 5 .1
      \f[
      O_{l,m}( \alpha + \theta , \beta ) = \sum_{k=-l}^l { \sqrt{ \frac{(l-k)!(l+k)!}{(l-|m|)!(l+|m|)!} } d^l_{km}( \theta ) O_{l,k}( \alpha, \beta ) }
      \f]
      * Because we store only P_lm for l >= 0 and m >= 0 we use the symetry
      * \f$ O_{l,-m} = \bar{ O_{l,m} } (-1)^m \f$
      * with \f$ \theta \f$ in \f$ [0,\pi] \f$
      *
      * This function rotate a local vector by an angle inclination \f$ \theta \f$
      * The formula used is present in several paper, but we refer to
      * Implementation of rotation-based operators for Fast Multipole Method in X10
      * At page 5 .1
      \f[
      M_{l,m}( \alpha + \theta, \beta ) = \sum_{k=-l}^l{ \sqrt{ \frac{(l-|m|)!(l+|m|)!}{(l-k)!(l+k)!} } d^l_{km}( \theta ) M_{l,k}( \alpha, \beta ) }
      \f]
      * Because we store only P_lm for l >= 0 and m >= 0 we use the relation of symetrie as:
      * \f$ M_{l,-m} = \bar{ M_{l,m} } (-1)^m \f$
      * Theta should be in [0,pi]
      *
      * Remark about the structure of the structure of the matrixes DlmkCoef[O/M](Minus)Theta.
      * It is composed of "P" small matrix.
      * The matrix M(l) (0 <= l <= P) has a size of (l*2+1)
      * It means indexes are going from -l to l for column and row.
      \f[
       l = 0: ( -0 <= m <= 0 ; -0 <= k <= 0) \\
       [X] \\
       l = 1: ( -1 <= m <= 1 ; -1 <= k <= 1) \\
       [X X X] \\
       [X X X] \\
       [X X X] \\
       ...
      \f]
      * The size of such matrix is: 1x1 + 3x3 + ... + (2P+1)x(2P+1)
      */
    void precomputeRotationVectors() {
        // We will need a Sqrt(factorial[x-y]*factorial[x+y]) so we precompute it
        FReal sqrtDoubleFactorials[P+1][P+1];
        for(int l = 0 ; l <= P ; ++l ){
            for(int m = 0 ; m <= l ; ++m )
                { sqrtDoubleFactorials[l][m] = sqrt(factorials[l-m]*factorials[l+m]); }
        }

        // We compute the rotation matrix, we do not need 343 matrix
        // We will compute only a part of it since we compute the inclinaison angle.
        // inclinaison(+/-x,+/-y,z) = inclinaison(+/-y,+/-x,z)
        // we put the negative (-theta) with a negative x
        typedef FReal (*pMatrixDlmk) [2*P+1][2*P+1];
        pMatrixDlmk dlmkMatrix[7][4][7];
        // Allocate matrix
        for(int idxX = 0 ; idxX < 7 ; ++idxX)
            for(int idxY = 0 ; idxY < 4 ; ++idxY)
                for(int idxZ = 0 ; idxZ < 7 ; ++idxZ) {
                    dlmkMatrix[idxX][idxY][idxZ] = new DLMK;//FReal[P+1][2*P+1][2*P+1];
                }

        // First we compute special vectors:
        DlmkBuild0(dlmkMatrix[0+3][0][1+3]);    // theta = 0
        DlmkBuildPi(dlmkMatrix[0+3][0][-1+3]);  // theta = Pi
        DlmkBuild(dlmkMatrix[1+3][0][0+3],FReal(0.),FReal(1.)); // theta = Pi/2
        DlmkInverse(dlmkMatrix[-1+3][0][0+3],dlmkMatrix[1+3][0][0+3]); // theta = -Pi/2
        // Then other angle
        for(int x = 1 ; x <= 3 ; ++x){
            for(int y = 0 ; y <= x ; ++y){
                for(int z = 1 ; z <= 3 ; ++z){
                    const FReal x2y2 = FReal(x*x + y*y);
                    const FReal pr = sqrt( x2y2 + FReal(z*z) );
                    // FReal(z)/pr,Sqrt(x2y2)/pr = cos(Theta),sin(Theta) of (x,y,z) in spherical coordinates
                    DlmkBuild(dlmkMatrix[x+3][y][z+3], FReal(z)/pr, sqrt(x2y2)/pr);
                    // For inclinaison between ]pi/2;pi[
                    DlmkZNegative(dlmkMatrix[x+3][y][(-z)+3],dlmkMatrix[x+3][y][z+3]);
                    // For inclinaison between ]pi;3pi/2[
                    DlmkInverseZNegative(dlmkMatrix[(-x)+3][y][(-z)+3],dlmkMatrix[x+3][y][z+3]);
                    // For inclinaison between ]3pi/2;2pi[
                    DlmkInverse(dlmkMatrix[(-x)+3][y][z+3],dlmkMatrix[x+3][y][z+3]);
                }
            }
        }

        /////////////////////////////////////////////////////////////////
        // Manage angle for M2M/L2L

        const int index_P0 = atLm(P,0);
        // For all possible child (morton indexing from 0 to 7)
        for(int idxChild = 0 ; idxChild < 8 ; ++idxChild){
            // Retrieve relative position of child to parent
            const FReal x = FReal((idxChild&4)? -boxWidth : boxWidth);
            const FReal y = FReal((idxChild&2)? -boxWidth : boxWidth);
            // compute azimuth
            FReal phi = atan2(y,x);
            if (phi < 0) phi += FReal(2.0*M_PI);
            // First compute azimuth rotation
            // compute the last part with l == P
            {
                int index_lm = index_P0;
                for(int m = 0 ; m <= P ; ++m, ++index_lm ){
                    const FReal mphi = (phi + FReal(M_PI_2)) * FReal(m);
                    const FReal c_mphi = cos(mphi);
                    const FReal s_mphi = sin(mphi);
                    // O_{l,m}( \alpha, \beta + \phi ) = e^{-i \phi m} O_{l,m}( \alpha, \beta )
                    rotationExpMinusImPhi[idxChild][index_lm] = std::complex<FReal> {c_mphi, -s_mphi};

                    // M_{l,m}( \alpha, \beta + \phi ) = e^{i \phi m} M_{l,m}( \alpha, \beta )
                    rotationExpImPhi[idxChild][index_lm] = std::complex<FReal> {c_mphi, s_mphi};
                }
            }
            // Then for l < P it just a copy of the previous computed vector
            {
                int index_lm = 0;
                // for l < P
                for(int l = 0 ; l < P ; ++l)
                    {
                    // take the l + 1 numbers from the vector with l' = P
                    copyall(rotationExpMinusImPhi[idxChild] + index_lm, rotationExpMinusImPhi[idxChild] + index_P0, l + 1);
                    copyall(rotationExpImPhi[idxChild] + index_lm, rotationExpImPhi[idxChild] + index_P0, l + 1);
                    // index(l+1,0) = index(l,0) + l + 1
                    index_lm += l + 1;
                    }
            }
            { // Then compute the inclinaison rotation
                // For the child parent relation we always have a inclinaison
                // for (1,1,1) or (1,1,-1)
                const int dx = 1;
                const int dy = 1;
                const int dz = (idxChild&1)?-1:1;

                int index_lmk = 0;
                for(int l = 0 ; l <= P ; ++l){
                    for(int m = 0 ; m <= l ; ++m ){
                        { // for k == 0
                            const FReal d_lmk_minusTheta = dlmkMatrix[-dx+3][dy][dz+3][l][m+P][0+P];
                            const FReal d_lmk            = dlmkMatrix[dx+3][dy][dz+3][l][m+P][0+P];
                            // \sqrt{ \frac{(l-k)!(l+k)!}{(l-|m|)!(l+|m|)!} }
                            const FReal Ofactor = sqrtDoubleFactorials[l][0]/sqrtDoubleFactorials[l][m];
                            const FReal Mfactor = sqrtDoubleFactorials[l][m]/sqrtDoubleFactorials[l][0];

                            DlmkCoefOTheta[idxChild][index_lmk]      = Ofactor * d_lmk;
                            DlmkCoefMTheta[idxChild][index_lmk]      = Mfactor * d_lmk;
                            DlmkCoefOMinusTheta[idxChild][index_lmk] = Ofactor * d_lmk_minusTheta;
                            DlmkCoefMMinusTheta[idxChild][index_lmk] = Mfactor * d_lmk_minusTheta;

                            ++index_lmk;
                        }
                        // for 0 < k
                        FReal minus_1_pow_k = -1.0;
                        for(int k = 1 ; k <= l ; ++k){
                            const FReal d_lm_minus_k            = dlmkMatrix[dx+3][dy][dz+3][l][m+P][-k+P];
                            const FReal d_lmk                   = dlmkMatrix[dx+3][dy][dz+3][l][m+P][k+P];
                            const FReal d_lm_minus_k_minusTheta = dlmkMatrix[-dx+3][dy][dz+3][l][m+P][-k+P];
                            const FReal d_lmk_minusTheta        = dlmkMatrix[-dx+3][dy][dz+3][l][m+P][k+P];

                            const FReal Ofactor = sqrtDoubleFactorials[l][k]/sqrtDoubleFactorials[l][m];
                            const FReal Mfactor = sqrtDoubleFactorials[l][m]/sqrtDoubleFactorials[l][k];

                            // for k negatif
                            DlmkCoefOTheta[idxChild][index_lmk]      = Ofactor * (d_lmk + minus_1_pow_k * d_lm_minus_k);
                            DlmkCoefMTheta[idxChild][index_lmk]      = Mfactor * (d_lmk + minus_1_pow_k * d_lm_minus_k);
                            DlmkCoefOMinusTheta[idxChild][index_lmk] = Ofactor * (d_lmk_minusTheta + minus_1_pow_k * d_lm_minus_k_minusTheta);
                            DlmkCoefMMinusTheta[idxChild][index_lmk] = Mfactor * (d_lmk_minusTheta + minus_1_pow_k * d_lm_minus_k_minusTheta);
                            ++index_lmk;
                            // for k positif
                            DlmkCoefOTheta[idxChild][index_lmk]      = Ofactor * (d_lmk - minus_1_pow_k * d_lm_minus_k);
                            DlmkCoefMTheta[idxChild][index_lmk]      = Mfactor * (d_lmk - minus_1_pow_k * d_lm_minus_k);
                            DlmkCoefOMinusTheta[idxChild][index_lmk] = Ofactor * (d_lmk_minusTheta - minus_1_pow_k * d_lm_minus_k_minusTheta);
                            DlmkCoefMMinusTheta[idxChild][index_lmk] = Mfactor * (d_lmk_minusTheta - minus_1_pow_k * d_lm_minus_k_minusTheta);
                            ++index_lmk;

                            minus_1_pow_k = -minus_1_pow_k;
                        }
                    }
                }
            }
        }

        // Manage angle for M2L for all possible cases
        for(int idxX = -3 ; idxX <= 3 ; ++idxX ){
            for(int idxY = -3 ; idxY <= 3 ; ++idxY ){
                for(int idxZ = -3 ; idxZ <= 3 ; ++idxZ ){
                    // Test if it is not a neighbors
                    if( idxX < -1 || 1 < idxX || idxY < -1 || 1 < idxY || idxZ < -1 || 1 < idxZ ){
                        // Build relative position between target and source
                        const int position = ((( (idxX+3) * 7) + (idxY+3))) * 7 + idxZ + 3;
                        FReal phi = atan2(-FReal(idxY)*boxWidth,-FReal(idxX)*boxWidth);
                        if (phi < 0) phi += FReal(2.0*M_PI);
                        // Compute azimuth rotation vector
                        // first compute the last part with l == P
                        {
                            int index_lm = index_P0;
                            for(int m = 0 ; m <= P ; ++m, ++index_lm ){
                                const FReal mphi = (phi + FReal(M_PI_2)) * FReal(m);
                                const FReal c_mphi = cos(mphi);
                                const FReal s_mphi = sin(mphi);
                                // O_{l,m}( \alpha, \beta + \phi ) = e^{-i \phi m} O_{l,m}( \alpha, \beta )
                                rotationM2LExpMinusImPhi[position][index_lm] = std::complex<FReal> {c_mphi, -s_mphi};
                                // M_{l,m}( \alpha, \beta + \phi ) = e^{i \phi m} M_{l,m}( \alpha, \beta )
                                rotationM2LExpImPhi[position][index_lm] = std::complex<FReal> {c_mphi, s_mphi};
                            }
                        }
                        // Then for l < P copy the subpart of the previous vector
                        {
                            int index_lm = 0;
                            for(int l = 0 ; l < P ; ++l){
                                copyall(rotationM2LExpMinusImPhi[position] + index_lm,
                                                   rotationM2LExpMinusImPhi[position] + index_P0,
                                                   l + 1);
                                copyall(rotationM2LExpImPhi[position] + index_lm,
                                                   rotationM2LExpImPhi[position] + index_P0,
                                                   l + 1);
                                index_lm += l + 1;
                            }
                        }
                        // Compute inclination vector
                        {
                            // We have to find the right d_lmk matrix
                            int dx = 0 , dy = 0, dz = 0;
                            // if x == 0 && y == 0 it means we have an inclination of 0 or PI
                            if(idxX == 0 && idxY == 0){
                                dx = 0;
                                dy = 0;
                                // no matter if z is big, we want [0][0][1] or [0][0][-1]
                                if( idxZ < 0 ) dz = 1;
                                else dz = -1;
                            }
                            // if z == 0 we have an inclination of Pi/2
                            else if ( idxZ == 0){
                                dx = 1;
                                dy = 0;
                                dz = 0;
                            }
                            // else we take the right indexes
                            else {
                                dx = std::max(abs(idxX),abs(idxY));
                                dy = std::min(abs(idxX),abs(idxY));
                                dz = -idxZ;
                            }

                            int index_lmk = 0;
                            for(int l = 0 ; l <= P ; ++l){
                                for(int m = 0 ; m <= l ; ++m ){
                                    { // k == 0
                                        const FReal d_lmk            = dlmkMatrix[dx+3][dy][dz+3][l][m+P][0+P];
                                        const FReal d_lmk_minusTheta = dlmkMatrix[-dx+3][dy][dz+3][l][m+P][0+P];

                                        // \sqrt{ \frac{(l-k)!(l+k)!}{(l-|m|)!(l+|m|)!} }
                                        const FReal Ofactor = sqrtDoubleFactorials[l][0]/sqrtDoubleFactorials[l][m];
                                        const FReal Mfactor = sqrtDoubleFactorials[l][m]/sqrtDoubleFactorials[l][0];

                                        DlmkCoefM2LOTheta[position][index_lmk]      = Ofactor * d_lmk;
                                        DlmkCoefM2LMMinusTheta[position][index_lmk] = Mfactor * d_lmk_minusTheta;
                                        ++index_lmk;
                                    }
                                    FReal minus_1_pow_k = -1.0;
                                    for(int k = 1 ; k <= l ; ++k){
                                        const FReal d_lm_minus_k            = dlmkMatrix[dx+3][dy][dz+3][l][m+P][-k+P];
                                        const FReal d_lmk                   = dlmkMatrix[dx+3][dy][dz+3][l][m+P][k+P];

                                        const FReal d_lm_minus_k_minusTheta = dlmkMatrix[-dx+3][dy][dz+3][l][m+P][-k+P];
                                        const FReal d_lmk_minusTheta        = dlmkMatrix[-dx+3][dy][dz+3][l][m+P][k+P];

                                        const FReal Ofactor = sqrtDoubleFactorials[l][k]/sqrtDoubleFactorials[l][m];
                                        const FReal Mfactor = sqrtDoubleFactorials[l][m]/sqrtDoubleFactorials[l][k];

                                        DlmkCoefM2LOTheta[position][index_lmk]      = Ofactor * (d_lmk + minus_1_pow_k * d_lm_minus_k);
                                        DlmkCoefM2LMMinusTheta[position][index_lmk] = Mfactor * (d_lmk_minusTheta + minus_1_pow_k * d_lm_minus_k_minusTheta);
                                        ++index_lmk;

                                        DlmkCoefM2LOTheta[position][index_lmk]      = Ofactor * (d_lmk - minus_1_pow_k * d_lm_minus_k);
                                        DlmkCoefM2LMMinusTheta[position][index_lmk] = Mfactor * (d_lmk_minusTheta - minus_1_pow_k * d_lm_minus_k_minusTheta);
                                        ++index_lmk;

                                        minus_1_pow_k = -minus_1_pow_k;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        // Deallocate matrix
        for(int idxX = 0 ; idxX < 7 ; ++idxX)
            for(int idxY = 0 ; idxY < 4 ; ++idxY)
                for(int idxZ = 0 ; idxZ < 7 ; ++idxZ) {
                    delete[] dlmkMatrix[idxX][idxY][idxZ];
                }
    }

    ///////////////////////////////////////////////////////
    // d_lmk computations
    // This part is constitued of 6 functions :
    // DlmkBuild computes the matrix for angle in \f$ ]0;\pi/2] \f$
    // DlmkBuild0 computes the matrix for angle 0
    // DlmkBuildPi computes the matrix for angle pi
    // Then, others use the d_lmk to build a rotated matrix:
    // DlmkZNegative computes for angle \f$ \theta ]pi/2;pi[ \f$  using \f$ d_lmk(pi- \theta) \f$
    // DlmkInverseZNegative computes for angle \f$ \theta ]pi;3pi/2[ \f$ using \f[ d_lmk(\theta-pi) \f$
    // DlmkInverse computes for angle \f$ \theta ]3pi/2;2pi[ \f] using \f$ d_lmk(2pi- \theta) \f$

    /** Compute \f$ d_lmk \f$ for \f$ \theta = 0 \f$
      * \f[
      * d^l_{m,k}( \theta ) = \delta_{m,k}
      * \f]
      \f$ \delta \f$ is the Kronecker symbol
      */
    void DlmkBuild0(DLMK dlmk) const {
        for(int l = 0 ; l <= P ; ++l){
            for(int m = -l ; m <= l ; ++m){
                // first put 0 every where
                for(int k = -l ; k <= l ; ++k){
                    dlmk[l][P+m][P+k] = FReal(0.0);
                }
                // then replace per 1 for m == k
                dlmk[l][P+m][P+m] = FReal(1.0);
            }
        }
    }

    /** Compute \f$ d_mlk \f$ for \f$ \theta = \pi \f$
      * \f[
      * d^l_{m,k}( \theta ) = (-1)^{l+k} \delta_{m,k}
      * \f]
      \f$ \delta \f$ is the Kronecker symbol
      */
    void DlmkBuildPi(DLMK dlmk) const
        {
        for(int l = 0 ; l <= P ; ++l)
            {
            for(int m = -l ; m <= l ; ++m)
                {
                // put 0 every where
                for(int k = -l ; k <= l ; ++k)
                    { dlmk[l][P+m][P+k] = FReal(0.0); }
                // -1^l+k * 1 where m == k
                dlmk[l][P+m][P-m] = ((l+m)&0x1 ? FReal(-1) : FReal(1));
                }
            }
        }

    /** Compute \f$ d_mlk \f$ for \f$ \theta = ]\pi/2;\pi[ \f$
      * \f[
      * d^l_{m,k}( \theta ) = (-1)^{l+m} d^l_{m,-k}( \pi - \theta )
      * \f]
      */
    void DlmkZNegative(DLMK dlmk,const DLMK dlmkZPositif) const
        {
        for(int l = 0 ; l <= P ; ++l)
            {
            for(int m = -l ; m <= l ; ++m)
                {
                // if l+m is odd
                if( (l+m)&0x1 )
                    {
                    // put -1 every where
                    for(int k = -l ; k <= l ; ++k)
                        { dlmk[l][P+m][P+k] = -dlmkZPositif[l][P+m][P-k]; }
                    }
                else
                    {
                    // else just copy
                    for(int k = -l ; k <= l ; ++k)
                        { dlmk[l][P+m][P+k] = dlmkZPositif[l][P+m][P-k]; }
                    }
                }
            }
        }

    /** Compute \f$ d_mlk \f$ for \f$ \theta = ]\pi;3\pi/2[ \f$
      * \f[
      * d^l_{m,k}( \theta ) = (-1)^{l+m} d^l_{-m,k}( \theta - \pi )
      * \f]
      */
    void DlmkInverseZNegative(DLMK dlmk,const DLMK dlmkZPositif) const
        {
        for(int l = 0 ; l <= P ; ++l)
            {
            for(int m = -l ; m <= l ; ++m)
                {
                if( (l+m)&0x1 )
                    {
                    for(int k = -l ; k <= l ; ++k)
                        { dlmk[l][P+m][P+k] = -dlmkZPositif[l][P-m][P+k]; }
                    }
                else
                    {
                    for(int k = -l ; k <= l ; ++k)
                        { dlmk[l][P+m][P+k] = dlmkZPositif[l][P-m][P+k]; }
                    }
                }
            }
        }

    /** Compute \f$ d_mlk \f$ for \f$ \theta = ]3\pi/2;2\pi[ \f$
      * \f[
      * d^l_{m,k}( \theta ) = (-1)^{m+k} d^l_{m,k}( 2 \pi - \theta )
      * \f]
      */
    void DlmkInverse(DLMK dlmk, const DLMK dlmkZPositif) const
        {
        for(int l = 0 ; l <= P ; ++l)
            {
            for(int m = -l ; m <= l ; ++m)
                {
                // we start with k == -l, so if (k+m) is odd
                if( (l+m)&0x1 )
                    {
                    // then we start per (-1)
                    for(int k = -l ; k < l ; k+=2)
                        {
                        dlmk[l][P+m][P+k] = -dlmkZPositif[l][P+m][P+k];
                        dlmk[l][P+m][P+k+1] = dlmkZPositif[l][P+m][P+k+1];
                        }
                    // l is always odd
                    dlmk[l][P+m][P+l] = -dlmkZPositif[l][P+m][P+l];
                    }
                else
                    {
                    // else we start per (+1)
                    for(int k = -l ; k < l ; k+=2)
                        {
                        dlmk[l][P+m][P+k] = dlmkZPositif[l][P+m][P+k];
                        dlmk[l][P+m][P+k+1] = -dlmkZPositif[l][P+m][P+k+1];
                        }
                    // l is always odd
                    dlmk[l][P+m][P+l] = dlmkZPositif[l][P+m][P+l];
                    }
                }
            }
        }


    /** Compute d_mlk for \f$ \theta = ]0;\pi/2[ \f$
      * This used the second formula from the paper:
      * Fast and accurate determination of the wigner rotation matrices in FMM
      *
      * We use formula 28,29 to compute "g" then 25,26,27 for the recurrence.
      * theta should be in \f$ [0;\pi] \f$ as the inclinaison angle
      */
    void DlmkBuild(DLMK dlmk, const FReal cosTheta, const FReal sinTheta)
        {
        const FReal F0 = FReal(0.0);
        const FReal F1 = FReal(1.0);
        const FReal F2 = FReal(2.0);

        // First compute g
        FReal g[SizeArray];
        {// Equ 29
            // g{0,0} = 1
            g[0] = F1;

            // g{l,0} = sqrt( (2l - 1) / 2l) g{l-1,0}  for l > 0
            {
                int index_l0 = 1;
                FReal fl = F1;
                for(int l = 1; l <= P ; ++l, ++fl ){
                    g[index_l0] = sqrt((fl*F2-F1)/(fl*F2)) * g[index_l0-l];
                    index_l0 += l + 1;
                }
            }
            // g{l,m} = sqrt( (l - m + 1) / (l+m)) g{l,m-1}  for l > 0, 0 < m <= l
            {
                int index_lm = 2;
                FReal fl = F1;
                for(int l = 1; l <= P ; ++l, ++fl ){
                    FReal fm = F1;
                    for(int m = 1; m <= l ; ++m, ++index_lm, ++fm ){
                        g[index_lm] = sqrt((fl-fm+F1)/(fl+fm)) * g[index_lm-1];
                    }
                    ++index_lm;
                }
            }
        }
        { // initial condition
            // Equ 28
            // d{l,m,l} = -1^(l+m) g{l,m} (1+cos(theta))^m sin(theta)^(l-m) , For l > 0, 0 <= m <= l
            int index_lm = 0;
            FReal sinTheta_pow_l = F1;
            for(int l = 0 ; l <= P ; ++l){
                // build variable iteratively
                FReal minus_1_pow_lm = l&0x1 ? FReal(-1) : FReal(1);
                FReal cosTheta_1_pow_m = F1;
                FReal sinTheta_pow_l_minus_m = sinTheta_pow_l;
                for(int m = 0 ; m <= l ; ++m, ++index_lm){
                    dlmk[l][P+m][P+l] = minus_1_pow_lm * g[index_lm] * cosTheta_1_pow_m * sinTheta_pow_l_minus_m;
                    // update
                    minus_1_pow_lm = -minus_1_pow_lm;
                    cosTheta_1_pow_m *= F1 + cosTheta;
                    sinTheta_pow_l_minus_m /= sinTheta;
                }
                // update
                sinTheta_pow_l *= sinTheta;
            }
        }
        { // build the rest of the matrix
            FReal fl = F1;
            for(int l = 1 ; l <= P ; ++l, ++fl){
                FReal fk = fl;
                for(int k = l ; k > -l ; --k, --fk){
                    // Equ 25
                    // For l > 0, 0 <= m < l, -l < k <= l, cos(theta) >= 0
                    // d{l,m,k-1} = sqrt( l(l+1) - m(m+1) / l(l+1) - k(k-1)) d{l,m+1,k}
                    //            + (m+k) sin(theta) d{l,m,k} / sqrt(l(l+1) - k(k-1)) (1+cos(theta))
                    FReal fm = F0;
                    for(int m = 0 ; m < l ; ++m, ++fm){
                        dlmk[l][P+m][P+k-1] =
                                (sqrt((fl*(fl+F1)-fm*(fm+F1))/(fl*(fl+F1)-fk*(fk-F1))) * dlmk[l][P+m+1][P+k])
                                + ((fm+fk)*sinTheta*dlmk[l][P+m][P+k]/(sqrt(fl*(fl+F1)-fk*(fk-F1))*(F1+cosTheta)));
                    }
                    // Equ 26
                    // For l > 0, -l < k <= l, cos(theta) >= 0
                    // d{l,l,k-1} = (l+k) sin(theta) d{l,l,k} / sqrt(l(l+1)-k(k-1)) (1+cos(theta))
                    dlmk[l][P+l][P+k-1] = (fl+fk)*sinTheta*dlmk[l][P+l][P+k]/(sqrt(fl*(fl+F1)-fk*(fk-F1))*(F1+cosTheta));
                }
                // Equ 27
                // d{l,m,k} = -1^(m+k) d{l,-m,-k}  , For l > 0, -l <= m < 0, -l <= k <= l
                for(int m = -l ; m < 0 ; ++m){
                    FReal minus_1_pow_mk = (m-l)&0x1 ? FReal(-1) : FReal(1);
                    for(int k = -l ; k <= l ; ++k){
                        dlmk[l][P+m][P+k] = minus_1_pow_mk * dlmk[l][P-m][P-k];
                        minus_1_pow_mk = -minus_1_pow_mk;
                    }
                }
            }
        }
    }

    // Multiplication for rotation
    // Here we have two functions that are optimized to compute the rotation fast

    /** This function use a d_lmk vector to rotate the vec multipole or local vector.
      * The result is copied in vec.
      * Please see the structure of dlmk to understand this function.
      */
    static void RotationYWithDlmk(Expansion &vec, const FReal* dlmkCoef)
        {
        const Expansion originalVec = vec; //copy
        int index_l0 = 0; // atLm(l,0)
        for(int l = 0 ; l <= P ; ++l)
            {
            const Coef* const o = originalVec.data() + index_l0;
            for(int m = 0 ; m <= l ; ++m)
                {
                Coef res = dlmkCoef[0]*o[0]; // k == 0: same coef for real and imaginary
                ++dlmkCoef;
                for(int k = 1 ; k <= l ; ++k, dlmkCoef += 2)
                    {
                    // dlmkCoef contains first the real coef then the imaginary one
                    Coef d;
                    setPairs(d,dlmkCoef[0],dlmkCoef[1]);
                    res += d*o[k];
                    }
                vec[index_l0 + m] = res;
                }
            index_l0 += l + 1;
            }
        }

    /** This function is computing dest[:] *= src[:] */
    static void RotationZVectorsMul(Expansion & dest, const std::complex<FReal>* src)
        { for(int i=0;i<SizeArray;i++) mulComplex(dest[i],src[i]); }

    /** Return the position of a leaf from its tree coordinate
      * This is used only for the leaf
      */
    Eigen::Vector<FReal,Nodes::DIM> getLeafCenter(const std::array<int,Nodes::DIM> coordinate) const
        {
        return Eigen::Vector<FReal,Nodes::DIM>(
                    FReal(coordinate[0]) * widthAtLeafLevel + widthAtLeafLevelDiv2 + boxCorner.x(),
                    FReal(coordinate[1]) * widthAtLeafLevel + widthAtLeafLevelDiv2 + boxCorner.y(),
                    FReal(coordinate[2]) * widthAtLeafLevel + widthAtLeafLevelDiv2 + boxCorner.z());
        }

public:

    /** Constructor, needs system information */
    FRotationKernel( const int inTreeHeight, const FReal inBoxWidth, const Eigen::Vector<FReal,Nodes::DIM>& inBoxCenter):
        boxWidth(inBoxWidth),
        treeHeight(inTreeHeight),
        widthAtLeafLevel(inBoxWidth/FReal(1 << (inTreeHeight-1))),
        widthAtLeafLevelDiv2(widthAtLeafLevel/2),
        boxCorner(inBoxCenter.x()-(inBoxWidth/2),inBoxCenter.y()-(inBoxWidth/2),inBoxCenter.z()-(inBoxWidth/2))
            {
            M2MTranslationCoef.resize(inTreeHeight-1);
            L2LTranslationCoef.resize(inTreeHeight-1);
            M2LTranslationCoef.resize(inTreeHeight);
            precomputeFactorials();
            precomputeTranslationCoef();
            precomputeRotationVectors();
            }

    /** do nothing destructor */
    ~FRotationKernel(){}

    /** Return position in the array of the l,m couple
      * P[atLm(l,m)] => P{l,m}
      * 0
      * 1 2
      * 3 4 5
      * 6 7 8 9 ...
      */
    static int atLm(const int l, const int m) { return ((l*(l+1))>>1) + m; } // summation series over l + m => (l*(l+1))/2 + m

    /** Compute the associated legendre polynomial from {0,0} to {P,P} by recurrence for \f$ \cos(\theta) \f$
      * see https://mathworld.wolfram.com/AssociatedLegendrePolynomial.html for the math
      * The formula has been taken from:
      * Fast and accurate determination of the wigner rotation matrices in the fast multipole method
      * Formula (22)
      \f[ P_{0,0} = 1 \f]
      \f[ P_{1,0} = cos( \theta ) \f]
      \f[ P_{1,1} = -sin( \theta ) \f]
      \f[ P_{l,l} = (2l-1) sin( \theta ) P_{l-1,l-1} ,l \ge 0 \f]
      \f[ P_{l,l-1} = (2l-1) cos( \theta ) P_{l-1,l-1} ,l \ge 0 \f]
      \f[ P_{l,m} = \frac{(2l-1) cos( \theta ) P_{l-1,m} - (l+m-1) P_{l-2,m}x}{(l-k)} ,l \ge 1, 0 \leq m \le l-1 \f]
      * To init the recurrence, legendre[0|1|2] are set before calling computeLegendre
      */
    static void computeLegendre(FReal legendre[])
        {
        const FReal CosTheta(legendre[1]);    // P_1,0 = cos(theta)
        const FReal invSinTheta(legendre[2]); // P_1,1 = -sin(theta)
        // work with pointers
        FReal* legendre_l1_m1 = legendre;     // P{l-2,m} starts with P_{0,0} = 1
        FReal* legendre_l1_m  = legendre + 1; // P{l-1,m} starts with P_{1,0} = cos(theta)
        FReal* legendre_lm  = legendre + 3;   // P{l,m} starts with P_{2,0}

        // Compute using recurrence
        FReal l2_minus_1 = 3; // 2 * l - 1
        FReal fl = FReal(2.0);// To get 'l' as a float
        for(int l = 2; l <= P ; ++l, ++fl )
            {
            FReal lm_minus_1 = fl - FReal(1.0); // l + m - 1
            FReal l_minus_m = fl;               // l - m
            for( int m = 0; m < l - 1 ; ++m )
                {
                // P_{l,m} = \frac{(2l-1) cos( \theta ) P_{l-1,m} - (l+m-1) P_{l-2,m}x}{(l-m)}
                *(legendre_lm++) = (l2_minus_1 * CosTheta * (*legendre_l1_m++) - (lm_minus_1++) * (*legendre_l1_m1++) )
                        / (l_minus_m--);
                }
            // P_{l,l-1} = (2l-1) cos( \theta ) P_{l-1,l-1}
            *(legendre_lm++) = l2_minus_1 * CosTheta * (*legendre_l1_m);
            // P_{l,l} = (2l-1) sin( \theta ) P_{l-1,l-1}
            *(legendre_lm++) = l2_minus_1 * invSinTheta * (*legendre_l1_m);
            // goto P_{l-1,0}
            ++legendre_l1_m;
            l2_minus_1 += FReal(2.0); // 2 * l - 1 => progress by two
            }
        }

    /** number of particles handled together by P2M and L2P, for the vectorization */
    static constexpr int W = 8;

    /** Regular solid harmonics of W points, relative to the center of a cell:
      * \f[
      * R_{l,m} = \frac{a^l}{(l+m)!} P_{l,m}(\cos \theta) e^{i m (\phi + \pi/2)}
      * \f]
      * They are polynomials of (x,y,z), computed by recurrence without any trigonometric function:
      * \f[ R_{m,m} = \frac{y - i x}{2m} R_{m-1,m-1} \f]
      * \f[ R_{l,m} = \frac{(2l-1) z R_{l-1,m} - a^2 R_{l-2,m}}{(l-m)(l+m)} \f]
      * The real and imaginary parts of R_{l,m} at point i are re[atLm(l,m)][i] and im[atLm(l,m)][i].
      */
    static void solidHarmonics(const FReal *x, const FReal *y, const FReal *z, FReal (*re)[W], FReal (*im)[W])
        {
        #pragma omp simd
        for(int i=0;i<W;i++)
            {
            re[0][i] = 1;
            im[0][i] = 0;
            }
        for(int m = 0 ; m <= P ; ++m)
            {
            const int mm = atLm(m,m);
            if(m > 0)
                {
                const int pp = atLm(m-1,m-1);
                const FReal c = FReal(1)/(2*m);
                #pragma omp simd
                for(int i=0;i<W;i++)
                    {
                    re[mm][i] = c*(y[i]*re[pp][i] + x[i]*im[pp][i]);
                    im[mm][i] = c*(y[i]*im[pp][i] - x[i]*re[pp][i]);
                    }
                }
            if(m < P) // l = m+1, there is no R_{l-2,m}
                {
                const int l1 = atLm(m+1,m);
                #pragma omp simd
                for(int i=0;i<W;i++)
                    {
                    re[l1][i] = z[i]*re[mm][i];
                    im[l1][i] = z[i]*im[mm][i];
                    }
                }
            for(int l = m+2 ; l <= P ; ++l)
                {
                const int lm = atLm(l,m);
                const int l1 = atLm(l-1,m);
                const int l2 = atLm(l-2,m);
                const FReal c = FReal(1)/((l-m)*(l+m));
                const FReal e = 2*l-1;
                #pragma omp simd
                for(int i=0;i<W;i++)
                    {
                    const FReal r2 = x[i]*x[i] + y[i]*y[i] + z[i]*z[i];
                    re[lm][i] = c*(e*z[i]*re[l1][i] - r2*re[l2][i]);
                    im[lm][i] = c*(e*z[i]*im[l1][i] - r2*im[l2][i]);
                    }
                }
            }
        }

    /** P2M
      * particles to multipole
      * @param inPole the multipole to fill using the particles
      * @param inParticles the particles from the same spacial box
      * The computation is based on the paper:
      * Parallelization of the fast multipole method, formula 10, page 3
      * \f[
      * \omega (q,a) = q \frac{a^{l}}{(l+|m|)!} P_{lm}(cos( \alpha ) )e^{-im \beta}
      * \f]
      */
    void P2M(CellClass* const inPole, const ContainerClass* const inParticles)
        {
        Expansion & w = inPole->getMultipole();
        const Eigen::Vector<FReal,Nodes::DIM> c = getLeafCenter(inPole->getCoordinate());
        const auto & positions = inParticles->getPositions();
        const FSize nb = inParticles->getNbParticles();
        alignas(64) FReal sr[NV][SizeArray][W] = {}, si[NV][SizeArray][W] = {}; // sums over the blocks
        for(FSize i0 = 0 ; i0 < nb ; i0 += W)
            {
            // the unused elements of the last block keep a zero charge
            alignas(64) FReal x[W]={}, y[W]={}, z[W]={}, q[NV][W]={};
            alignas(64) FReal re[SizeArray][W], im[SizeArray][W];
            const int n = std::min<FSize>(W, nb - i0);
            for(int i=0;i<n;i++)
                {
                x[i] = positions[i0+i].x() - c.x();
                y[i] = positions[i0+i].y() - c.y();
                z[i] = positions[i0+i].z() - c.z();
                for(int v=0;v<NV;v++) { q[v][i] = inParticles->getChargeValues(v)[i0+i]; }
                }
            solidHarmonics(x,y,z,re,im);
            for(int v=0;v<NV;v++)
                for(int k=0;k<SizeArray;k++)
                    {
                    #pragma omp simd
                    for(int i=0;i<W;i++)
                        {
                        sr[v][k][i] += q[v][i]*re[k][i];
                        si[v][k][i] += q[v][i]*im[k][i];
                        }
                    }
            }
        for(int v=0;v<NV;v++)
            for(int k=0;k<SizeArray;k++)
                for(int i=0;i<W;i++)
                    {
                    w[k][2*v] += sr[v][k][i];
                    w[k][2*v+1] += si[v][k][i];
                    }
        }

    /** M2M
      * Multipole to multipole
      * @param inPole the father (the boxe that contains other ones)
      * @param inChildren the box to take values from
      * @param inLevel the current computation level
      * the child array has a size of 8 elements (address if exists or 0 otherwise).
      * You must test if a pointer is 0 to know if an element exists inside this array.
      * The order of the M2M are driven by the Morton indexing (the children appear in the
      * array in increasing Morton index).
      * In binary: xyz, so 100 means 1 in x, 0 in y, 0 in z.
      * The operator A has been taken from :
      * Implementation of rotation-based operators for Fast Multipole Method in X10
      * At page 5 .1 as the operator A
      * \f[
      * O_{l,m}(a+b') = \sum_{j=|m|}^l{ \frac{ b^{l-j} }{ (l-j)! } O_{j,m}(a) }
      * \f]
      * As describe in the paper, when need first to rotate the SH then transfer using the formula and finally rotate back.
      */
    void M2M(CellClass* const inPole, const CellClass*const *const inChildren, const int inLevel)
        {
        // Get the translation coef for this level (same for all child)
        const auto & coef = M2MTranslationCoef[inLevel];
        Expansion source_w; // buffer to copy the source w allocated once
        // For all children
        for(int idxChild = 0 ; idxChild < 8 ; ++idxChild)
            {
            // if child exists
            if(inChildren[idxChild])
                {
                source_w = inChildren[idxChild]->getMultipole(); // copy sources

                // rotate it forward
                RotationZVectorsMul(source_w,rotationExpMinusImPhi[idxChild]);
                RotationYWithDlmk(source_w,DlmkCoefOTheta[idxChild]);

                // Translate it
                Expansion target_w;
                int index_lm = 0;
                for(int l = 0 ; l <= P ; ++l )
                    {
                    for(int m = 0 ; m <= l ; ++m, ++index_lm )
                        {
                        // w{l,m}(a+b) = sum(j=m:l, b^(l-j)/(l-j)! w{j,m}(a)
                        Coef w_lm{};
                        int index_jm = atLm(m,m);   // get atLm(l,m)
                        int index_l_minus_j = l-m;  // get l-j continuously
                        for(int j = m ; j <= l ; ++j, --index_l_minus_j, index_jm += j )
                            {
                            //const coef = (b^l-j) / (l-j)!;
                            w_lm += coef[index_l_minus_j] * source_w[index_jm];
                            }
                        target_w[index_lm] = w_lm;
                        }
                    }
                // Rotate it back
                RotationYWithDlmk(target_w,DlmkCoefOMinusTheta[idxChild]);
                RotationZVectorsMul(target_w,rotationExpImPhi[idxChild]);
                // Sum the result
                addall( inPole->getMultipole(), target_w);
                }
            }
        }

    /** M2L */
    void M2L(CellClass* const inLocal, const CellClass* inInteractions[], const int neighborPositions[], const int inSize, const int inLevel)
        {
        // To copy the multipole data allocated once
        Expansion source_w;
        // For all children
        for(int idxExistingNeigh = 0 ; idxExistingNeigh < inSize ; ++idxExistingNeigh)
            {
            const int idxNeigh = neighborPositions[idxExistingNeigh];
            // if interaction exits
            const auto & coef = M2LTranslationCoef[inLevel][idxNeigh];
            // Copy multipole data into buffer
            source_w = inInteractions[idxExistingNeigh]->getMultipole(); //copy

            // Rotate
            RotationZVectorsMul(source_w,rotationM2LExpMinusImPhi[idxNeigh]);
            RotationYWithDlmk(source_w,DlmkCoefM2LOTheta[idxNeigh]);

            // Transfer to u
            Expansion target_u;
            int index_lm = 0;
            for(int l = 0 ; l <= P ; ++l )
                {
                FReal minus_1_pow_m = 1.0;
                for(int m = 0 ; m <= l ; ++m, ++index_lm )
                    {
                    // u{l,m}(a-b) = sum(j=|m|:P-l, (j+l)!/b^(j+l+1) w{j,-m}(a)
                    Coef u_lm{};
                    int index_jl = m + l;       // get j+l
                    int index_jm = atLm(m,m);   // get atLm(l,m)
                    for(int j = m ; j <= P-l ; ++j, ++index_jl, index_jm += j )
                        {
                        // coef = (j+l)!/b^(j+l+1)
                        u_lm += coef[index_jl] * source_w[index_jm];
                        }
                    // because {l,-m} => {l,m} conjugate -1^m with -i
                    Coef conjugate;
                    setPairs(conjugate,minus_1_pow_m,-minus_1_pow_m);
                    target_u[index_lm] = conjugate*u_lm;
                    minus_1_pow_m = -minus_1_pow_m;
                    }
                }
            // Rotate it back
            RotationYWithDlmk(target_u,DlmkCoefM2LMMinusTheta[idxNeigh]);
            RotationZVectorsMul(target_u,rotationM2LExpMinusImPhi[idxNeigh]);
            // Sum
            addall(inLocal->getLocal(), target_u);
            }
        }

    /** L2L
      * Local to local
      * @param inLocal the father to take value from
      * @param inChildren the child to downward values (child may have already been impacted by M2L)
      * @param inLevel the current level of computation
      * the child array has a size of 8 elements (address if exists or 0 otherwise).
      * You must test if a pointer is 0 to know if an element exists inside this array.
      * The order of the M2M are driven by the Morton indexing (the children appear in the
      * array in increasing Morton index).
      * In binary: xyz, so 100 means 1 in x, 0 in y, 0 in z.
      * The operator C has been taken from :
      * Implementation of rotation-based operators for Fast Multipole Method in X10
      * At page 5 .1 as the operator C
      * \f[
      * M_{l,m}(a-b') = \sum_{j=l}^{\infty}{ \frac{ b^{j-l} }{ (j-l)! } M_{j,m}(a) } , \textrm{j bounded by P}
      * \f]
      * As describe in the paper, when need first to rotate the SH, transfer using the formula and rotate back.
      */
    void L2L(const CellClass* const inLocal, CellClass* *const inChildren, const int inLevel)
        {
        const auto & coef = L2LTranslationCoef[inLevel]; //Get the translation coef for this level (same for all child)
        Expansion source_u; // To copy the source local allocated once
        // For all children
        for(int idxChild = 0 ; idxChild < 8 ; ++idxChild)
            {
            // if child exists
            if(inChildren[idxChild])
                {
                source_u = inLocal->getLocal(); // Copy the local data into the buffer

                // Rotate
                RotationZVectorsMul(source_u,rotationExpImPhi[idxChild]);
                RotationYWithDlmk(source_u,DlmkCoefMTheta[idxChild]);

                // Translate
                Expansion target_u;
                for(int l = 0 ; l <= P ; ++l )
                    {
                    for(int m = 0 ; m <= l ; ++m )
                        {
                        // u{l,m}(r-b) = sum(j=0:P, b^(j-l)/(j-l)! u{j,m}(r);
                        Coef u_lm{};
                        int index_jm = atLm(l,m);   // get atLm(j,m)
                        int index_j_minus_l = 0;    // get l-j continously
                        for(int j = l ; j <= P ; ++j, ++index_j_minus_l, index_jm += j)
                            {// coef = b^j-l/j-l!
                            u_lm += coef[index_j_minus_l] * source_u[index_jm];
                            }
                        target_u[atLm(l,m)] = u_lm;
                        }
                    }
                // Rotate then sum in child
                RotationYWithDlmk(target_u,DlmkCoefMMinusTheta[idxChild]);
                RotationZVectorsMul(target_u,rotationExpMinusImPhi[idxChild]);
                addall(inChildren[idxChild]->getLocal(), target_u);
                }
            }
        }

    /** L2P
      * Local to particles
      * @param inLocal the leaf element (smaller box local element)
      * @param inParticles the list of particles inside this box
      * Equation is coming from the PhD report of Pierre Fortin.
      * Only the potential is computed (forces computation removed in scalFMMlight) using the following formula, page 36, formula 2.14 + 1:
      * \f[
      *  \Phi = \sum_{j=0}^P{\left( u_{j,0} I_{j,0}(r, \theta, \phi) + \sum_{k=1}^j{2 Re(u_{j,k} I_{j,k}(r, \theta, \phi))} \right)},
      *  \textrm{since } u_{l,-m} = (-1)^m \overline{ u_{l,m} }
      * \f]
      */
    void L2P(const CellClass* const inLocal, ContainerClass* const inParticles)
        {
        Expansion const & u = inLocal->getLocal();
        const Eigen::Vector<FReal,Nodes::DIM> c = getLeafCenter(inLocal->getCoordinate());
        const auto & positions = inParticles->getPositions();
        const FSize nb = inParticles->getNbParticles();
        for(FSize i0 = 0 ; i0 < nb ; i0 += W)
            {
            alignas(64) FReal x[W]={}, y[W]={}, z[W]={}, pot[NV][W]={};
            alignas(64) FReal re[SizeArray][W], im[SizeArray][W];
            const int n = std::min<FSize>(W, nb - i0);
            for(int i=0;i<n;i++)
                {
                x[i] = positions[i0+i].x() - c.x();
                y[i] = positions[i0+i].y() - c.y();
                z[i] = positions[i0+i].z() - c.z();
                }
            solidHarmonics(x,y,z,re,im);
            // potential = sum over l and m >= 0 of (-1)^l Re(u R), counted twice for m > 0
            int k = 0;
            for(int l=0;l<=P;l++)
                for(int m=0;m<=l;m++,k++)
                    {
                    const FReal f = ((l & 1) ? -1 : 1)*(m ? 2 : 1);
                    for(int v=0;v<NV;v++)
                        {
                        const FReal ur = f*u[k][2*v], ui = f*u[k][2*v+1];
                        #pragma omp simd
                        for(int i=0;i<W;i++) { pot[v][i] += ur*re[k][i] - ui*im[k][i]; }
                        }
                    }
            for(int v=0;v<NV;v++)
                for(int i=0;i<n;i++) { inParticles->getPotentials(v)[i0+i] += pot[v][i]; }
            }
        }

    /** P2P
      * Particles to particles
      * This functions should compute the inner interactions inside the target leaf,
      * and the interaction between the target and the list of neighbors.
      * This neighbor computation should be the same as P2POuter and thus,
      * internally this function may call P2POuter directly.
      *
      * The neighborPositions contains a value from 0 to 26 included which represent the relative
      * position of the neighbor given by:
      * (((idxX + 1) * 3) + (idxY +1)) * 3 + idxZ + 1   with idxX, idxY, and idxZ from -1 to 1.
      *
      * @param inTargets current box targets particles
      * @param inSources current box sources particles (can be == to targets)
      * @param inNeighbors the particles from direct neighbors (max length = 26)
      * @param inSize the number of direct neighbors
      * This function proceed the P2P using particlesMutualInteraction
      * The computation is done for interactions with index <= 13. (13 means current leaf (x;y;z) = (0;0;0)).
      * Calling this method in multithread should be done carefully.
      */
    void P2P(ContainerClass* const inTargets,
             const ContainerClass* const inSources,
             ContainerClass* const inNeighbors[],
             const int inSize) 
        {
        const ContainerClass* const srcPtr[1] = {inSources};
        FullRemote<FReal,ContainerClass>(inTargets,srcPtr,1);
        FullRemote<FReal,ContainerClass>(inTargets,inNeighbors,inSize);
        }

    /** Use mutual even if it is not useful and call particlesMutualInteraction */
    void P2PRemote(ContainerClass* const inTargets, const ContainerClass* const inNeighbors[], const int inSize)
        { FullRemote<FReal,ContainerClass>(inTargets,inNeighbors,inSize); }
};

#endif // FROTATIONKERNEL_HPP
