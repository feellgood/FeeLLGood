#include "mesh.h"
#include "meshUtils.h"
#include <utility>

using namespace Mesh;

/** \class BasicTri
BasicTri is a simplified version of the class Tri which contains only
the nodes, the surface region and the region.
It is used when checking the validity of the mesh is needed but
not all the triangle elements are needed.
*/
class BasicTri
    {
public:
    /** Constructor using the indices vector and the region. sRegion is false by default.
     * The nodes are sorted because it makes it easier to compare two BasicTri.
    */
    BasicTri(const std::array<int,3> &inds, const int idReg, const bool surface = false)
        : nodesInd({inds[0], inds[1], inds[2]}), idRegion(idReg), isSurfaceElement(surface)
        {
        int inversions = (nodesInd[0] > nodesInd[1])
                       + (nodesInd[1] > nodesInd[2])
                       + (nodesInd[0] > nodesInd[2]);
        std::sort(nodesInd.begin(), nodesInd.end());
        isFlipped = inversions % 2;
        }

    /** Constructor used to copy a surface region triangle */
    explicit BasicTri(const Triangle::Tri & tri)
        : BasicTri(tri.ind, tri.idxPrm, true)
        {}

    /**
     * Define a strict total order on BasicTri instances: the lexicographic order on the tuple
     * (nodesInd, isSurfaceElement, idRegion, isFlipped). In other words, apply in this order:
     *  - node index lists are compared in lexicographic order
     *  - tetrahedron faces sort before surface elements
     *  - sort by region number
     *  - no-flipped triangles sort before flipped triangles
     */
    bool operator<(const BasicTri & other) const
        {
        if (this->nodesInd != other.nodesInd)
            { return this->nodesInd < other.nodesInd; }
        if (this->isSurfaceElement != other.isSurfaceElement)
            { return this->isSurfaceElement < other.isSurfaceElement; }
        if (this->idRegion != other.idRegion)
            { return this->idRegion < other.idRegion; }
        return this->isFlipped < other.isFlipped;
        }

    /** The 3 node indices composing the triangle */
    std::array<int,3> nodesInd;

    /** index of the region of the triangle */
    int idRegion;

    /** If the triangle is in a surface region */
    bool isSurfaceElement;

    /** Whether the index order normalization flipped the triangle. */
    bool isFlipped;

    }; // class BasicTri

void mesh::infos(void) const
    {
    std::cout << "mesh:\n";
    std::cout << "  nodes:              " << getNbNodes() << '\n';
    std::cout << "  triangles:          " << tri.size() << '\n';
    std::cout << "  tetraedrons:        " << tet.size() << '\n';
    std::cout << "  total volume:       " << vol << '\n';
    }

double mesh::thiele(const int region /** region index, or -1 for all magnetic regions */) const
    {
    double sum = std::transform_reduce(EXEC_POL,magTet.begin(),magTet.end(),0.0,std::plus<>(),
            [this, region](const int idxElem)
                {//the lambda computes sq(sum(grad(u))) on the tetrahedron indexed by idxElem
                double val(0);
                const Tetra::Tet &te = tet[idxElem];
                if((te.idxPrm == region) || (region == -1))
                    {
                    Eigen::Matrix<double,Nodes::DIM,Tetra::N> u_nod;
                    for (int i = 0; i< Tetra::N; i++)
                        u_nod.col(i) = getNode_u(te.ind[i]);
                
                    Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> du_dz = u_nod * (te.da.col(Nodes::IDX_Z)).replicate(1,Tetra::NPI);
                
                    for(int npi=0;npi<Tetra::NPI;npi++)
                        val += du_dz.col(npi).dot(du_dz.col(npi)) * te.weight[npi];
                    }
                return val;
                });
    double volume(totalMagVol);
    if (region != -1)
        { volume = settings.paramTetra[region].volume; }
    double cross_section = volume/l.z();//average cross-section
    return 2.0*cross_section/sum;
    }


double mesh::avg(const std::function<double(Nodes::Node, Nodes::index)>& getter /**< [in] */,
                 Nodes::index d /**< [in] */,
                 int region /**< region index, or -1 for all magnetic regions */) const
    {
    double sum = std::transform_reduce(EXEC_POL, magTet.begin(), magTet.end(), 0.0,
                                       std::plus<>(),
                                       [this, &getter, &d, region](const int &idxElem)
                                       {
                                       const Tetra::Tet &te = tet[idxElem];
                                       if (te.idxPrm != region && region != -1)
                                           return 0.0;
                                       Eigen::Matrix<double,Tetra::NPI,1> val;
                                       te.interpolation(getter, d, val);
                                       return te.weight.dot(val);
                                       });
    double volume = (region == -1) ? totalMagVol : settings.paramTetra[region].volume;
    return sum / volume;
    }

double mesh::doOnNodes(const double init_val, const Nodes::index coord,
                     const std::function<bool(double, double)>& whatToDo) const
    {
    double result(init_val);
    std::for_each(node.begin(), node.end(),
                  [&result, coord, whatToDo](const Nodes::Node &n)
                  {
                  double val = n.p(coord);
                  if (whatToDo(val, result)) result = val;
                  });
    return result;
    }

bool mesh::controlTriangles()
    {
    if (tet.empty())
        {
        std::cerr << "Error: not a single tetrahedron is present in the mesh\n";
        return false;
        }

    // Build a sorted list of all the triangles in the mesh: both the faces of the tetrahedrons
    // and the (triangular) surface elements.
    std::vector<BasicTri> allTriCtnr;

    // First, add the faces of the tetrahedrons.
    for (const Tetra::Tet &tetrahedron : tet)
        {  // Add the faces of this tetrahedron, oriented outwards.
        const std::array<int,Tetra::N>& ind = tetrahedron.ind;
        const int region = tetrahedron.idxPrm;
        allTriCtnr.push_back(BasicTri({ind[0], ind[2], ind[1]}, region));
        allTriCtnr.push_back(BasicTri({ind[1], ind[2], ind[3]}, region));
        allTriCtnr.push_back(BasicTri({ind[2], ind[0], ind[3]}, region));
        allTriCtnr.push_back(BasicTri({ind[3], ind[0], ind[1]}, region));
        }

    // Then add the surface elements.
    for (Triangle::Tri &curTri : tri)
        { allTriCtnr.push_back(BasicTri(curTri)); }

    // Then sort: triangles that are topologically the same (same set of vertices) will end up
    // bunched together.
    std::sort(allTriCtnr.begin(), allTriCtnr.end());

    // Now walk the list of all the triangles in search for meshing errors.
    std::vector<std::array<int,3>> indNodTriToAdd;
    std::vector<std::pair<int,int>> regsTriToAdd;

    size_t low = 0;
    // For each triangle plus one time after
    for (size_t up = 1; up <= allTriCtnr.size(); up++)
        {
        // If the triangle is different
        if (up == allTriCtnr.size() || allTriCtnr[up].nodesInd != allTriCtnr[low].nodesInd)
            {
            if (!diffTriHandler(low, up, allTriCtnr, indNodTriToAdd, regsTriToAdd))
                { return false; }

            low = up;
            }
        }

    if (settings.paramTriangle[0].regName != "__default__")
        {
        std::cerr << "Internal Error: could not find default surface region.\n";
        return false;
        }

    // Create the missing surface regions
    std::map<std::pair<int,int>,size_t> volumesToSurfaceMap;
    for (std::pair<int,int> curPair : regsTriToAdd)
        {
        // Skip if this region pair has already been accounted for.
        if (volumesToSurfaceMap.count(curPair) > 0)
            { continue; }

        // Create the base name
        std::string baseName;
        const std::vector<Tetra::prm> &paramTetra = settings.paramTetra;
        if (curPair.first == -1)
            { baseName = ("surface(" + paramTetra[curPair.second].regName) + ')'; }
        else
            {
            baseName = "interface(" + paramTetra[curPair.first].regName;
            baseName += (", " + paramTetra[curPair.second].regName) + ')';
            }

        // Find a unique name for the current region
        std::string curName = baseName;
        bool isDuplicate = true;
        std::vector<Triangle::prm> &paramTriangle = settings.paramTriangle;
        for (int i = 0; isDuplicate; i++)
            {
            curName = baseName;
            if (i > 0)
                { curName += '.' + std::to_string(i); }
            isDuplicate = std::any_of(paramTriangle.begin(), paramTriangle.end(),
                [&curName](const Triangle::prm &region){ return region.regName == curName; });
            }

        // Add the surface region into paramTriangle and volumesToSurfaceMap
        Triangle::prm curPrm = paramTriangle[0];
        curPrm.regName = curName;
        paramTriangle.push_back(curPrm);
        volumesToSurfaceMap.insert(std::make_pair(curPair, paramTriangle.size() - 1));
        if (settings.verbose)
            { std::cout << "Info: created the surface region ‘" << curName << "’\n"; }
        }

    // Create the missings elements in tri
    for (size_t i = 0; i < regsTriToAdd.size(); i++)
        {
        size_t curIdxPrm = volumesToSurfaceMap[regsTriToAdd[i]];
        const std::array<int,3> &idx = indNodTriToAdd[i];
        tri.push_back(Triangle::Tri(node, curIdxPrm, {idx[0] + 1, idx[1] + 1, idx[2] + 1}));
        }

    // Update dMs on each triangular element.
    for (Triangle::Tri &curTri : tri)
        {
        BasicTri triangle(curTri);
        // Find the tetrahedron faces that match this surface element.
        auto face = std::lower_bound(allTriCtnr.begin(), allTriCtnr.end(), triangle,
                [](const BasicTri &a, const BasicTri &b){ return a.nodesInd < b.nodesInd; });
        for (; face != allTriCtnr.end() && face->nodesInd == triangle.nodesInd; face++)
            {
            if (!face->isSurfaceElement)
                {
                double Ms = settings.paramTetra[face->idRegion].Ms;
                bool isFlipped = triangle.isFlipped ^ face->isFlipped;
                curTri.dMs += isFlipped ? -Ms : Ms;
                }
            }
        }

    return true;
    }

bool mesh::checkDMIThickness() const
    {
    // Range of n.p over the nodes of each volume region, n being the normal of its DMI.
    const std::vector<Tetra::prm> &paramTetra = settings.paramTetra;
    std::vector<double> hmin(paramTetra.size(), INFINITY);
    std::vector<double> hmax(paramTetra.size(), -INFINITY);
    for (const Tetra::Tet &te : tet)
        {
        const Tetra::prm &region = paramTetra[te.idxPrm];
        if (region.DMI_interf == 0)
            { continue; }
        for (int i = 0; i < Tetra::N; i++)
            {
            double h = region.DMI_interf_n.dot(getNode_p(te.ind[i]));
            hmin[te.idxPrm] = std::min(hmin[te.idxPrm], h);
            hmax[te.idxPrm] = std::max(hmax[te.idxPrm], h);
            }
        }

    bool isCorrect = true;
    for (size_t idx = 0; idx < paramTetra.size(); idx++)
        {
        const Tetra::prm &region = paramTetra[idx];
        if (region.DMI_interf == 0 || hmax[idx] < hmin[idx])  // no DMI, or no tetrahedron
            { continue; }
        double extent = hmax[idx] - hmin[idx];
        double thickness = region.DMI_interf_thickness;
        bool isFinite = std::isfinite(thickness);
        if (!isFinite || std::abs(extent - thickness) > DMI_THICKNESS_TOL * thickness)
            {
            const Eigen::Vector3d &n = region.DMI_interf_n;
            std::cerr << "Error: mesh.volume_regions." << region.regName << ".DMI_interfacial: "
                      << "the extent of the region along the normal [" << n.x() << ", " << n.y()
                      << ", " << n.z() << "] is " << extent << " m, but thickness = " << thickness
                      << " m.\n";
            isCorrect = false;
            }
        }
    return isCorrect;
    }

bool mesh::diffTriHandler(const size_t low, const size_t up,
                          const std::vector<BasicTri> &allTriCtnr,
                          std::vector<std::array<int,3>> &indNodTriToAdd,
                          std::vector<std::pair<int,int>> &regsTriToAdd)
    {
    int idCurSurfReg = -1;
    int nbTetraFaces = 0;
    int nbSurfTri = 0;
    std::pair<int,int> pairIdCurVolRegs(-1, -1); // lexicographically sorted

    // Get the triangle's stats
    for (size_t i = low; i < up; i++)
        {
        if (allTriCtnr[i].isSurfaceElement)
            {
            idCurSurfReg = allTriCtnr[i].idRegion;
            nbSurfTri++;
            }
        else
            {
            nbTetraFaces++;
            if (allTriCtnr[i].idRegion > pairIdCurVolRegs.second)
                {
                pairIdCurVolRegs.first = pairIdCurVolRegs.second;
                pairIdCurVolRegs.second  = allTriCtnr[i].idRegion;
                }
            else
                { pairIdCurVolRegs.first = allTriCtnr[i].idRegion; }
            }
        }

    if (nbSurfTri == 0 && (nbTetraFaces == 1 ||
            (nbTetraFaces == 2 && pairIdCurVolRegs.first != pairIdCurVolRegs.second)))
        {   // If it is an interface or a surface triangle not in tri
        const BasicTri &triToCopy = allTriCtnr[low];
        std::array<int,3> &nodesInd = indNodTriToAdd.emplace_back(triToCopy.nodesInd);
        if (triToCopy.isFlipped)
            { std::swap(nodesInd[1], nodesInd[2]); }
        regsTriToAdd.push_back(pairIdCurVolRegs);
        }

    if (assertNoErrInTriangle(nbSurfTri, nbTetraFaces, pairIdCurVolRegs, idCurSurfReg))
        { return true; }
    else
        { return false; }
    }

bool mesh::assertNoErrInTriangle(const int nbSurfTri, const int nbTetraFaces,
                           const std::pair<int,int> pairIdVolRegs, const int idSurfReg)
    {
    if (nbSurfTri > 1)
        {
        std::cerr << "Error: bad mesh. " << nbSurfTri << " instances of"
                     " the same surface triangle have been found\n";
        return false;
        }
    else if (nbTetraFaces == 0)
        {
        std::cerr << "Error: bad mesh. A triangle which belongs to 1 "
                     "surface region and no tetrahedron has been found\n";
        return false;
        }
    else if (nbTetraFaces > 2)
        {
        if (nbSurfTri == 1)
            {
            std::cerr << "Error: bad mesh. A triangular face shared by " << nbTetraFaces
                      << " tetrahedrons has been found in the surface region " << idSurfReg << "\n";
            }
        else
            {
            std::cerr << "Error: bad mesh. A triangular face shared by "
                      << nbTetraFaces << " tetrahedrons has been found\n";
            }
        return false;
        }
    else if (nbTetraFaces == 2 && nbSurfTri == 1 && pairIdVolRegs.first == pairIdVolRegs.second)
        {
        std::cerr << "Error: bad mesh. An internal triangle has been "
                     "found in the surface region " << idSurfReg << "\n";
        return false;
        }
    else
        {
        return true;
        }
    }

void mesh::sortNodes(Nodes::index long_axis)
    {
    // Sort the nodes along this axis, indirectly through an array of indices.
    std::vector<int> permutation(node.size());
    std::iota(permutation.begin(), permutation.end(), 0);
    std::sort(permutation.begin(), permutation.end(),
              [this, long_axis](const int a, const int b)
              { return node[a].p(long_axis) < node[b].p(long_axis); });
    node_index.resize(node.size());
    for (size_t i = 0; i < node.size(); i++)
        node_index[permutation[i]] = i;

    // Actually sort the array of nodes.
    std::vector<Nodes::Node> node_copy(node);
    for (size_t i = 0; i < node.size(); i++)
        node[i] = node_copy[permutation[i]];

    // Update the indices stored in the elements.
    std::for_each(tet.begin(), tet.end(),
                  [this](Tetra::Tet &tetrahedron)
                  {
                      tetrahedron.ind[0] = node_index[tetrahedron.ind[0]];
                      tetrahedron.ind[1] = node_index[tetrahedron.ind[1]];
                      tetrahedron.ind[2] = node_index[tetrahedron.ind[2]];
                      tetrahedron.ind[3] = node_index[tetrahedron.ind[3]];
                  });
    std::for_each(tri.begin(), tri.end(),
                  [this](Triangle::Tri &triangle)
                  {
                      triangle.ind[0] = node_index[triangle.ind[0]];
                      triangle.ind[1] = node_index[triangle.ind[1]];
                      triangle.ind[2] = node_index[triangle.ind[2]];
                  });
    }

double mesh::surface(std::vector<int> &triIndices) const
    {
    double S(0);
    std::for_each(triIndices.begin(),triIndices.end(),[this,&S](const int idx)
                  { S += tri[idx].calc_surf(); });
    return S;
    }

void mesh::setExtSpaceField()
    {
    extSpaceField.resize(magTet.size());
    int k(0);
    std::for_each(magTet.begin(), magTet.end(), [this,&k](const int idx)
        {
        const Tetra::Tet &t = tet[idx];
        Eigen::Matrix<double,Nodes::DIM,Tetra::NPI> pg = t.getPtGauss();
        for(int i=0;i<Tetra::NPI;i++)
            { extSpaceField[k].col(i) = settings.getFieldSpace(pg.col(i)); }
        k++;
        });
    }

void mesh::setAbsorbingEnds()
    {
    AbsorbingEnds &ab = settings.absorb;
    const int nbRegions = settings.paramTetra.size();

    // selected regions: the listed ones, or all the volume regions
    std::vector<bool> selected(nbRegions, ab.regions.empty());
    for (const std::string &name : ab.regions)
        {
        auto it = std::find_if(settings.paramTetra.begin(), settings.paramTetra.end(),
                               [&name](const Tetra::prm &p) { return p.regName == name; });
        if (it == settings.paramTetra.end())
            {
            std::cerr << "Error: region \"" << name
                      << "\" of absorbing_ends.regions is not a volume region.\n";
            exit(1);
            }
        selected[it - settings.paramTetra.begin()] = true;
        }

    // extent of the union of the selected regions along the axis: the zones are at the ends of this
    // union, not at the ends of each region
    ab.lo = INFINITY;
    ab.hi = -INFINITY;
    for (int r = 0; r < nbRegions; r++)
        {
        if (!selected[r])
            { continue; }
        for (const int idx : volumeRegions[r])
            {
            for (int i = 0; i < Tetra::N; i++)
                {
                const double x = getNode_p(tet[idx].ind[i])(ab.axis);
                ab.lo = std::min(ab.lo, x);
                ab.hi = std::max(ab.hi, x);
                }
            }
        }
    if (!(ab.lo <= ab.hi))
        {
        std::cerr << "Error: absorbing_ends: the selected regions have no tetrahedron.\n";
        exit(1);
        }
    if (2 * ab.length > ab.hi - ab.lo)
        {
        std::cerr << "Error: absorbing_ends: the two zones overlap (2 x length = " << 2 * ab.length
                  << " m > extent of the regions along the axis = " << ab.hi - ab.lo << " m).\n";
        exit(1);
        }

    std::string regionNames;
    for (int r = 0; r < nbRegions; r++)
        {
        if (!selected[r] || volumeRegions[r].empty())
            { continue; }
        Tetra::prm &p = settings.paramTetra[r];
        if (p.Ms > 0 && p.alpha_LLG > ab.alpha_max)
            {
            std::cerr << "Warning: absorbing_ends: alpha_max = " << ab.alpha_max
                      << " < alpha_LLG = " << p.alpha_LLG << " of region " << p.regName
                      << " (damping decreasing towards the ends).\n";
            }
        p.absorbing = true;
        regionNames += (regionNames.empty() ? "" : ", ") + p.regName;
        }
    if (settings.verbose)
        {
        const char axis = "XYZ"[ab.axis];
        std::cout << "absorbing ends:    " << axis << " in [" << ab.lo << ", " << ab.lo + ab.length
                  << "] and [" << ab.hi - ab.length << ", " << ab.hi << "] m, alpha up to "
                  << ab.alpha_max << " (regions " << regionNames << ")\n";
        }
    }
