#pragma once
#include <Eigen/IterativeLinearSolvers>
#include "NonconformInterface.h"

namespace DG
{
    namespace SLAE
    {
        void build(const unsigned int nRegions,
            double* bilinearAdjusments,
            double* interiorCrossAdjusments,
            const size_t regionsStartTetrahedronsIndexes[],
            const size_t regionsInteriorFacesStartIndexes[],
            const size_t surfacesFacesStartIndexes[],
            const size_t tetBaseFacesIndexes[],
            const size_t tetNeigbourFacesIndexes[],
            const NonconformInterface nonconformInterfaces[],
            const unsigned int nNonconformInterfaces,
            unsigned int** interfacesFragmentsTrianglesIndexes,
            unsigned int* interfacesFragmentsCount,
            double** nonconformCrossAdjusments,
            Eigen::Index regionsDOFsStartIndexes[],
            Eigen::Triplet<double, Eigen::Index>* tripletIt);
    }
}

