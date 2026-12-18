#define BOOST_TEST_MODULE fmmTest

#include <boost/test/unit_test.hpp>
#include <array>
#include <cmath>
#include <memory>
#include <random>
#include <vector>

#include "../src/fmm_demag.h"

/*
 * the potentials computed by the FMM with scalFMMlight are compared to direct sums. The charges of the
 * NVALS potentials are independent: an error is detected if they are mixed up.
 * */

BOOST_AUTO_TEST_SUITE(ut_fmm)

BOOST_AUTO_TEST_CASE(fmm_direct_sum)
    {
    using namespace scal_fmm;
    const int nbTargets = 500;
    const int nbSources = 3000;
    const int nbLevels = 4;

    std::mt19937 gen(1);
    std::uniform_real_distribution<double> distrib(-1.0, 1.0);
    auto randomPoint = [&gen, &distrib]()
        {
        const double x = distrib(gen), y = distrib(gen), z = distrib(gen);
        return Eigen::Vector3d(x, y, z);
        };

    OctreeClass tree(nbLevels, std::min(SizeSubLevels, nbLevels - 1), boxWidth, boxCenter);
    std::vector<Eigen::Vector3d> targets, sources;
    for (int i = 0; i < nbTargets; i++)
        {
        targets.push_back(randomPoint());
        tree.insert(targets[i], FParticleType::FParticleTypeTarget, i);
        }
    std::array<std::vector<double>, NVALS> charges;
    for (int j = 0; j < nbSources; j++)
        {
        sources.push_back(randomPoint());
        tree.insert(sources[j], FParticleType::FParticleTypeSource, j, 0.0);
        for (int v = 0; v < NVALS; v++)
            { charges[v].push_back(distrib(gen)); }
        }
    tree.forEachLeaf([&charges](LeafClass *leaf)
        {
        ContainerClass *src = leaf->getSrc();
        for (size_t k = 0; k < src->getNbParticles(); k++)
            {
            for (int v = 0; v < NVALS; v++)
                { src->setChargeValue(v, k, charges[v][src->getIndexes()[k]]); }
            }
        leaf->getTargets()->setPotentialsToZero();
        });
    tree.forEachCell([](CellClass *cell) { cell->resetToInitialState(); });

    // on the heap: the kernel contains several MB of precomputed coefficients
    auto kernel = std::make_unique<KernelClass>(nbLevels, boxWidth, boxCenter);
    FmmClass algo(&tree, kernel.get());
    algo.execute();

    std::array<double, NVALS> error2 = {}, norm2 = {};
    int nbChecked = 0;
    tree.forEachLeaf([&](LeafClass *leaf)
        {
        const ContainerClass *tgt = leaf->getTargets();
        for (size_t k = 0; k < tgt->getNbParticles(); k++, nbChecked++)
            {
            for (int v = 0; v < NVALS; v++)
                {
                double direct = 0;
                for (int j = 0; j < nbSources; j++)
                    { direct += charges[v][j] / (targets[tgt->getIndexes()[k]] - sources[j]).norm(); }
                error2[v] += std::pow(tgt->getPotential(v, k) - direct, 2);
                norm2[v] += direct * direct;
                }
            }
        });

    BOOST_TEST(nbChecked == nbTargets);
    for (int v = 0; v < NVALS; v++)
        {
        const double error = std::sqrt(error2[v] / norm2[v]);
        BOOST_TEST_MESSAGE("potential " << v << ": relative error " << error);
        BOOST_TEST(error < 1e-3);
        }
    }

BOOST_AUTO_TEST_SUITE_END()
