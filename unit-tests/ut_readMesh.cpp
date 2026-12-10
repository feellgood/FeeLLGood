#define BOOST_TEST_MODULE readMeshTest

#include <boost/test/unit_test.hpp>

#include <map>
#include <random>
#include <iostream>
#include <gmsh.h>

#include "tags.h"
#include "mesh.h"
#include "ut_tools.h"
#include "ut_config.h"

// see https://gitlab.onelab.info/gmsh/gmsh/blob/gmsh_4_10_5/tutorials/c++/x1.cpp for more about reading .msh files

BOOST_AUTO_TEST_SUITE(ut_readMesh)

BOOST_AUTO_TEST_CASE(read_ellipsoid)
    {
    using namespace tags::msh;
    gmsh::initialize();

    std::string fileName("../examples/ellipsoid.msh");
    gmsh::open(fileName);

    std::string name;
    gmsh::model::getCurrent(name);
    int dim = gmsh::model::getDimension();
    std::cout << "Model " << name << " (" << dim << "D)\n";
    BOOST_CHECK(name == "ellipsoid");
    BOOST_CHECK(dim == DIM_OBJ_3D);

    std::vector<std::size_t> nodeT;
    std::vector<double> nodeC, nodeP;
    gmsh::model::mesh::getNodes(nodeT, nodeC, nodeP, -1,-1); // all nodes of the mesh
    BOOST_CHECK(nodeT.size() == 167);

    std::vector<int> elemTypes;
    gmsh::model::mesh::getElementTypes(elemTypes, DIM_OBJ_3D, -1);
    BOOST_CHECK(elemTypes.size() == 1); // only one type of element allowed
    BOOST_CHECK(elemTypes[0] == TYP_ELEM_TETRAEDRON); // only Tetrahedrons

    gmsh::model::mesh::getElementTypes(elemTypes, DIM_OBJ_2D, -1);
    BOOST_CHECK(elemTypes.size() == 1); // only one type of element allowed
    BOOST_CHECK(elemTypes[0] == TYP_ELEM_TRIANGLE); // only Triangles

    std::vector<std::pair<int, int> > physGroups;
    gmsh::model::getPhysicalGroups(physGroups,-1); // -1 for all
    std::for_each(physGroups.begin(),physGroups.end(),[]( std::pair<int, int> &pGroup)
        {
        std::string physGroupName;
        gmsh::model::getPhysicalName(pGroup.first, pGroup.second, physGroupName);
        std::cout << pGroup.first << " ; "<< pGroup.second <<  " Name= " << physGroupName << std::endl;
        if (pGroup.first == DIM_OBJ_3D)
            {
            std::vector<std::size_t> elemTags, nodeTags;
            gmsh::model::mesh::getElementsByType(TYP_ELEM_TETRAEDRON,elemTags, nodeTags );
            std::cout << "3D:\n\telemTags.size= " << elemTags.size() << std::endl;
            std::cout << "\tnodeTags.size= " << nodeTags.size() << std::endl;
            BOOST_CHECK(elemTags.size() == 499);
            BOOST_CHECK(nodeTags.size() == 1996);
            }
        else if (pGroup.first == DIM_OBJ_2D)
            {
            std::vector<std::size_t> elemTags, nodeTags;
            gmsh::model::mesh::getElementsByType(TYP_ELEM_TRIANGLE,elemTags, nodeTags );
            std::cout << "2D:\n\telemTags.size= " << elemTags.size() << std::endl;
            std::cout << "\tnodeTags.size= " << nodeTags.size() << std::endl;
            BOOST_CHECK(elemTags.size() == 274);
            BOOST_CHECK(nodeTags.size() == 822);
            }
        } );
    gmsh::clear();
    gmsh::finalize();
    }

BOOST_AUTO_TEST_CASE(controlTriangles)
    {
    // Init basic settings
    Settings shortSet;
    shortSet.paramTetra.emplace_back().regName = "whole_volume";
    shortSet.paramTriangle.emplace_back().regName = "whole_surface";

    std::cout << "Checking the cuboid with a duplicated surface region triangle...\n";
    shortSet.setPbName("meshes/bad_cuboid_1.msh");
    Mesh::mesh badCuboid1(shortSet, true);
    std::stringstream logOutput;
    std::streambuf *buf = std::cerr.rdbuf(logOutput.rdbuf());   // Capture the stderr log output
    bool isCorrect = badCuboid1.controlTriangles();
    BOOST_CHECK(!isCorrect);
    BOOST_CHECK(logOutput.str() == "Error: bad mesh. 2 instances of the same surface triangle have been found\n");
    std::cout << "Done checking the cuboid with a duplicated surface region triangle\n";

    std::cout << "Checking the cuboid with a triangle which isn't in a tetrahedron...\n";
    shortSet.setPbName("meshes/bad_cuboid_2.msh");
    Mesh::mesh badCuboid2(shortSet, true);
    logOutput.str("");
    isCorrect = badCuboid2.controlTriangles();
    BOOST_CHECK(!isCorrect);
    BOOST_CHECK(logOutput.str() == "Error: bad mesh. A triangle which belongs "
                                   "to 1 surface region and no tetrahedron has been found\n");
    std::cout << "Done checking the cuboid with a triangle which isn't in a tetrahedron\n";

    std::cout << "Checking the cuboid with 3 identical triangles in the same tetrahedron...\n";
    shortSet.setPbName("meshes/bad_cuboid_3.msh");
    Mesh::mesh badCuboid3(shortSet, true);
    logOutput.str("");
    isCorrect = badCuboid3.controlTriangles();
    BOOST_CHECK(!isCorrect);
    BOOST_CHECK(logOutput.str() == "Error: bad mesh. A triangular face shared by 3 tetrahedrons has been found\n");
    std::cout << "Done checking the cuboid with 3 identical triangles in the same tetrahedron\n";

    std::cout << "Checking the cuboid with an internal surface region triangle...\n";
    shortSet.setPbName("meshes/bad_cuboid_4.msh");
    Mesh::mesh badCuboid4(shortSet, true);
    logOutput.str("");
    isCorrect = badCuboid4.controlTriangles();
    BOOST_CHECK(!isCorrect);
    BOOST_CHECK(logOutput.str() == "Error: bad mesh. An internal triangle has been "
                                   "found in the surface region 1\n");
    std::cout << "Done checking the cuboid with an internal surface region triangle\n";

    std::cerr.rdbuf(buf);  // Restore stderr
    std::cout << "Done testing controlTriangles()\n";
    }

/* meshes/two_cubes.msh holds two unit cubes side by side: the volume region "left" is
 * [0,1]x[0,1]x[0,1] and "right" is [1,2]x[0,1]x[0,1]. Each cube is split into 6 tetrahedra along
 * its diagonal from (0,0,0) to (1,1,1), so that both cubes are triangulated alike on the shared
 * face x = 1. The node numbers are shuffled, and half of the tetrahedra are listed with a negative
 * orientation. As the mesh has no surface elements, controlTriangles() creates all of them: the
 * 20 triangles of the outer surface and the 2 triangles of the interface. */
BOOST_AUTO_TEST_CASE(orientation_of_created_surfaces)
    {
    // Try both orders of the volume regions, as the interface orientation depends on idxPrm.
    const std::vector<std::vector<std::string>> regionOrders = {{"left", "right"},
                                                                {"right", "left"}};
    const std::map<std::string, double> Ms = {{"left", 1e6}, {"right", 3e5}};
    for (const std::vector<std::string> &regions : regionOrders)
        {
        Settings settings;  // holds the "__default__" regions
        for (const std::string &name : regions)
            {
            Tetra::prm p = settings.paramTetra[0];
            p.regName = name;
            p.Ms = Ms.at(name);
            settings.paramTetra.push_back(p);
            }
        settings.setPbName("meshes/two_cubes.msh");
        Mesh::mesh msh(settings, true);
        BOOST_REQUIRE(msh.controlTriangles());
        BOOST_CHECK(msh.tri.size() == 22);

        // Map each tetrahedron face, given by its sorted node indices, to its tetrahedrons.
        std::map<std::array<int,3>, std::vector<int>> faceToTets;
        for (size_t t = 0; t < msh.tet.size(); t++)
            for (int k = 0; k < Tetra::N; k++)
                {
                std::array<int,3> face;
                for (int i = 0, j = 0; j < Tetra::N; j++)
                    {
                    if (j != k)
                        { face[i++] = msh.tet[t].ind[j]; }
                    }
                std::sort(face.begin(), face.end());
                faceToTets[face].push_back(t);
                }

        // Every created surface element must point out of the adjacent tetrahedron of lowest
        // idxPrm: outwards on the outer surface, from the first listed region to the second one
        // on the interface. Its dMs must have the matching sign.
        for (const Triangle::Tri &tri : msh.tri)
            {
            std::array<int,3> face = tri.ind;
            std::sort(face.begin(), face.end());
            const std::vector<int> &tets = faceToTets[face];
            BOOST_REQUIRE(tets.size() == 1 || tets.size() == 2);
            const Tetra::Tet *inner = &msh.tet[tets[0]];
            const Tetra::Tet *outer = nullptr;
            if (tets.size() == 2)
                {
                outer = &msh.tet[tets[1]];
                if (outer->idxPrm < inner->idxPrm)
                    { std::swap(inner, outer); }
                }
            Eigen::Vector3d tetCenter = Eigen::Vector3d::Zero();
            for (int i = 0; i < Tetra::N; i++)
                { tetCenter += msh.getNode_p(inner->ind[i]) / Tetra::N; }
            Eigen::Vector3d triCenter = Eigen::Vector3d::Zero();
            for (int i = 0; i < Triangle::N; i++)
                { triCenter += msh.getNode_p(tri.ind[i]) / Triangle::N; }
            BOOST_CHECK(tri.n.dot(triCenter - tetCenter) > 0);

            double expected_dMs = settings.paramTetra[inner->idxPrm].Ms;
            if (outer)
                { expected_dMs -= settings.paramTetra[outer->idxPrm].Ms; }
            BOOST_CHECK(tri.dMs == expected_dMs);
            }
        }
    }

/* meshes/slab.msh holds the box [0,4]x[0,2]x[0,1], in nm (default length_unit), split into 6
 * tetrahedra: its extent is 4 nm along x, 2 nm along y and 1 nm along z. */
BOOST_AUTO_TEST_CASE(checkDMIThickness)
    {
    Settings settings;
    Tetra::prm p = settings.paramTetra[0];
    p.regName = "slab";
    settings.paramTetra.push_back(p);
    settings.setPbName("meshes/slab.msh");
    Mesh::mesh slab(settings);  // not simplified: checkDMIThickness() needs volumeRegions
    Tetra::prm &region = settings.paramTetra.back();

    // Set the interfacial DMI of the slab as the settings reader does, check its thickness, and
    // return the error message.
    auto check = [&](const double D, const double thickness, const Eigen::Vector3d &normal,
                     const bool expected)
        {
        region.DMI_interf_D = D;
        region.DMI_interf_thickness = thickness;
        region.DMI_interf_n = normal.normalized();
        region.DMI_interf = (D == 0) ? 0 : D / thickness;
        std::stringstream logOutput;
        std::streambuf *buf = std::cerr.rdbuf(logOutput.rdbuf());  // capture stderr
        BOOST_CHECK(slab.checkDMIThickness() == expected);
        std::cerr.rdbuf(buf);
        return logOutput.str();
        };

    const Eigen::Vector3d ex = Eigen::Vector3d::UnitX(), ez = Eigen::Vector3d::UnitZ();
    BOOST_CHECK(check(1e-12, 1e-9, ez, true).empty());       // exact thickness
    BOOST_CHECK(check(1e-12, 1.005e-9, ez, true).empty());   // within the tolerance
    BOOST_CHECK(check(1e-12, 0.995e-9, -ez, true).empty());  // the sign of the normal is free
    BOOST_CHECK(check(0, 7e-9, ex, true).empty());           // no DMI: nothing to check

    std::string message = check(1e-12, 1.02e-9, ez, false);  // beyond the tolerance
    BOOST_CHECK(message.find("mesh.volume_regions.slab.DMI_interfacial") != std::string::npos);
    BOOST_CHECK(!check(1e-12, 1e-9, ex, false).empty());     // wrong normal: extent 4 nm
    BOOST_CHECK(!check(1e-12, 1, ez, false).empty());        // thickness in nm instead of m
    BOOST_CHECK(!check(1e-12, NAN, ez, false).empty());      // not a number
    std::cout << "message for a wrong thickness: " << message;
    }

BOOST_AUTO_TEST_SUITE_END()
