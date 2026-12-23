#include "linear_algebra.h"

void LinAlgebra::base_projection() const
    {
    std::mt19937 gen(rand());  // random number generator: standard Mersenne twister initialized
                               // with pseudo-random seed
    std::uniform_real_distribution<> distrib(0.0, 1.0);
    double r = distrib(gen);

    msh->setBasis(M_2_PI * r);
    }

void LinAlgebra::buildInitGuess(std::vector<double> &G) const
    {
    std::fill(G.begin(), G.end(), 0);
    for (int i = 0; i < NOD; i++)
        {
        if (msh->magNode[i])
            {
            G[2*i  ] = msh->getProj_ep(i);
            G[2*i+1] = msh->getProj_eq(i);
            }
        }
    }

void LinAlgebra::prepareElements(const Eigen::Vector3d &Hext /**< [in] applied field */,
                                 const timing &t_prm /**< [in] */) const
    {
    // it might be more efficient to build calc_Hext inside the loop
    std::function<Eigen::Matrix<double,Nodes::DIM,Tetra::NPI>(void)> calc_Hext =
                  [&Hext](void)
                      {
                      Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> H;
                      H.colwise() = Hext;  // set all columns of H to Hext
                      return H;
                      };

    const std::vector<int> &magTet = msh->magTet;
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < magTet.size(); k++)
        {
        Tetra::Tet &tet = msh->tet[magTet[k]];
        tet.integrales(paramTet[tet.idxPrm], t_prm, calc_Hext, idx_dir, DW_vz/gamma0, absorb);
        }
    }

void LinAlgebra::prepareElements(const double A_Hext /**< [in] amplitude applied field (might be
                                                       time dependant)*/,
                                 const timing &t_prm /**< [in] */) const
    {
    const std::vector<int> &magTet = msh->magTet;
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < magTet.size(); k++)
        {
        Tetra::Tet &tet = msh->tet[magTet[k]];
        Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> sp_H = extSpaceField[tet.idx];
        std::function< Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> (void)> calc_Hext =
        [&sp_H, &A_Hext](void)
            {
            Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> H = A_Hext * sp_H;
            return H;
            };
        tet.integrales(paramTet[tet.idxPrm], t_prm, calc_Hext, idx_dir, DW_vz/gamma0, absorb);
        }
    }
