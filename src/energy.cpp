#include "fem.h"

using namespace Nodes;

void Fem::energy(const double t, Settings &settings)
    {
    std::fill(E.begin(),E.end(),0);
    Etot = 0.0;
    Eigen::Vector3d Hext{NAN, NAN, NAN};  // only valid if field type is RtoR3
    double fieldAmp = NAN;                // only valid if field type is R4toR3
    if (settings.getFieldType() == RtoR3) {
        Hext = settings.getField(t);
    } else if (settings.getFieldType() == R4toR3) {
        fieldAmp = settings.getFieldTime(t);
    }

    std::for_each(msh.magTet.begin(), msh.magTet.end(),
                  [this, &Hext, fieldAmp, &settings](const int idxElem)
                      {
                      const Tetra::Tet &te = msh.tet[idxElem];
                      const Tetra::prm &param = settings.paramTetra[te.idxPrm];
                      Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> u,dudx,dudy,dudz,rot_u;
                      Eigen::Matrix<double,Tetra::NPI,1> phi;

                      te.interpolation(Nodes::get_u<NEXT>, u, dudx, dudy, dudz);
                      te.interpolation(Nodes::get_phi<NEXT>, phi);

                      E[EXCHANGE] += te.exchangeEnergy(param, dudx, dudy, dudz);
                      if (param.DMI != 0.0)
                          {
                          rot_u = te.rot_U(dudx, dudy, dudz);
                          E[DMI_BULK] += te.DMIBulkEnergy(param, u, rot_u); }
                      if (param.DMI_interf != 0.0)
                          { E[DMI_INTERFACIAL] += te.DMIInterfEnergy(param, u, dudx, dudy); }
                      E[DEMAG] += te.demagEnergy(param, dudx, dudy, dudz, phi);

                      if (param.K != 0.0)
                          { E[ANISOTROPY] += te.uniaxialAnisotropyEnergy(param, u); }
                      if (param.K3 != 0.0)
                          { E[ANISOTROPY] += te.cubicAnisotropyEnergy(param, u); }

                      switch (settings.getFieldType())
                          {
                          case RtoR3:
                              E[ZEEMAN] += te.zeemanEnergy(param, Hext, u);
                              break;
                          case R4toR3:
                              E[ZEEMAN] += te.zeemanEnergy(param, fieldAmp, msh.extSpaceField, u);
                              break;
                          default:
                              E[ZEEMAN] = NAN;
                          }
                      });

    std::for_each(msh.magTri.begin(), msh.magTri.end(),
                  [this, &settings](const int idxElem)
                      {
                      const Triangle::Tri &fa =msh.tri[idxElem];
                      const Triangle::prm &param = settings.paramTriangle[fa.idxPrm];
                      Eigen::Matrix<double,Triangle::NPI,1> phi;
                      Eigen::Matrix<double,Nodes::DIM,Triangle::NPI> u;

                      fa.interpolation(Nodes::get_u<NEXT>, u);
                      fa.interpolation(Nodes::get_phi<NEXT>, phi);

                      if (param.Ks != 0.0)
                          { E[ANISOTROPY] += fa.anisotropyEnergy(param, u); }
                      
                      E[DEMAG] += fa.demagEnergy(u, phi);
                      });
    Etot = std::reduce(E.begin(),E.end());//sum of all terms
    if (settings.verbose && (Etot > Etot0))
        { std::cout << "WARNING: energy increased from " << Etot0 << " to " << Etot << "\n"; }
    }
