#include "SLAE.h"
#include "Bases.h"
#include "ElementLAC.h"
#include "FaceLAC.h"

namespace DG
{
	namespace SLAE
	{
        static Eigen::Triplet<double, Eigen::Index>* computeAdjusmentsTriplets(const double* tetrahedronsAdjusmentsIt,
            const size_t nTetrahedrons,
            const uint8_t nLocalDOFs,
            const Eigen::Index startIndex,
            Eigen::Triplet<double, Eigen::Index>* tripletsIt)
        {
            Eigen::Index iIndex = startIndex;
            for (size_t k = 0; k < nTetrahedrons; ++k)
            {
                for (uint8_t i = 0; i < nLocalDOFs; ++i)
                {
                    tetrahedronsAdjusmentsIt += i;
                    *tripletsIt = { iIndex, iIndex, *tetrahedronsAdjusmentsIt };
                    ++tripletsIt;
                    ++tetrahedronsAdjusmentsIt;

                    Eigen::Index jIndex = iIndex + 1;
                    for (uint8_t j = i + 1; j < nLocalDOFs; ++j)
                    {
                        *tripletsIt = { iIndex, jIndex, *tetrahedronsAdjusmentsIt };
                        ++tripletsIt;
                        *tripletsIt = { jIndex, iIndex, *tetrahedronsAdjusmentsIt };
                        ++tripletsIt;
                        ++tetrahedronsAdjusmentsIt;

                        ++jIndex;
                    }
                    ++iIndex;
                }
            }

            return tripletsIt;
        }

        static Eigen::Triplet<double, Eigen::Index>* computeAdjusmentsTriplets(const double* crossAdjusmentsIt,
            const size_t nCrossElements,
            const size_t* baseFaceIndexIt,
            const size_t* neigbourFaceIndexIt,
            const uint8_t nLocalDOFs,
            const Eigen::Index startIndex,
            Eigen::Triplet<double, Eigen::Index>* tripletsIt)
        {
            for (size_t k = 0; k < nCrossElements; ++k)
            {
                Eigen::Index jInitIndex = startIndex + (*neigbourFaceIndexIt >> 2) * nLocalDOFs;

                Eigen::Index iIndex = startIndex + (*baseFaceIndexIt >> 2) * nLocalDOFs;
                for (uint8_t i = 0; i < nLocalDOFs; ++i)
                {
                    Eigen::Index jIndex = jInitIndex;
                    for (uint8_t j = 0; j < nLocalDOFs; ++j)
                    {
                        *tripletsIt = { iIndex, jIndex, *crossAdjusmentsIt };
                        ++tripletsIt;
                        *tripletsIt = { jIndex, iIndex, *crossAdjusmentsIt };
                        ++tripletsIt;
                        ++jIndex;
                        ++crossAdjusmentsIt;
                    }
                    ++iIndex;
                }

                ++baseFaceIndexIt;
                ++neigbourFaceIndexIt;
            }

            return tripletsIt;
        }

        static Eigen::Triplet<double, Eigen::Index>* computeAdjusmentsTriplets(const double* crossAdjusmentsIt,
            const unsigned int nCrossElements,
            const size_t* baseFaceIndexes,
            const size_t* neigbourFaceIndexes,
            const unsigned int* interfaceFragmentTriangleIndexes,
            const uint8_t nLocalDOFs,
            const Eigen::Index startIndexes[2],
            Eigen::Triplet<double, Eigen::Index>* tripletsIt)
        {
            const unsigned int* interfaceFragmentSide1TriangleIndexIt = interfaceFragmentTriangleIndexes;
            const unsigned int* interfaceFragmentSide2TriangleIndexIt = interfaceFragmentTriangleIndexes + nCrossElements;

            for (unsigned int k = 0; k < nCrossElements; ++k)
            {
                Eigen::Index jInitIndex = startIndexes[1] + (neigbourFaceIndexes[*interfaceFragmentSide2TriangleIndexIt] >> 2) * nLocalDOFs;

                Eigen::Index iIndex = startIndexes[0] + (baseFaceIndexes[*interfaceFragmentSide1TriangleIndexIt] >> 2) * nLocalDOFs;
                for (uint8_t i = 0; i < nLocalDOFs; ++i)
                {
                    Eigen::Index jIndex = jInitIndex;
                    for (uint8_t j = 0; j < nLocalDOFs; ++j)
                    {
                        *tripletsIt = { iIndex, jIndex, *crossAdjusmentsIt };
                        ++tripletsIt;
                        *tripletsIt = { jIndex, iIndex, *crossAdjusmentsIt };
                        ++tripletsIt;
                        ++jIndex;
                        ++crossAdjusmentsIt;
                    }
                    ++iIndex;
                }

                ++interfaceFragmentSide2TriangleIndexIt;
                ++interfaceFragmentSide1TriangleIndexIt;
            }

            return tripletsIt;
        }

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
            Eigen::Triplet<double, Eigen::Index>* tripletIt)
        {
            Eigen::Index volumeDOFsStartIndex = 0;
            for (unsigned int i = 0; i < nRegions; ++i)
            {
                regionsDOFsStartIndexes[i] = volumeDOFsStartIndex - regionsStartTetrahedronsIndexes[i] * LinearLagrangeBasis::N_FUNCTIONS;
                size_t nTetrahedrons = regionsStartTetrahedronsIndexes[i + 1] - regionsStartTetrahedronsIndexes[i];
                tripletIt = computeAdjusmentsTriplets(bilinearAdjusments,
                    nTetrahedrons,
                    LinearLagrangeBasis::N_FUNCTIONS,
                    volumeDOFsStartIndex,
                    tripletIt);

                size_t nVolumeDOFs = nTetrahedrons * LinearLagrangeBasis::N_FUNCTIONS;

                size_t nInteriorFaces = regionsInteriorFacesStartIndexes[i + 1] - regionsInteriorFacesStartIndexes[i];
                tripletIt = computeAdjusmentsTriplets(interiorCrossAdjusments,
                    nInteriorFaces,
                    tetBaseFacesIndexes + regionsInteriorFacesStartIndexes[i],
                    tetNeigbourFacesIndexes + regionsInteriorFacesStartIndexes[i],
                    LinearLagrangeBasis::N_FUNCTIONS,
                    regionsDOFsStartIndexes[i],
                    tripletIt);

                bilinearAdjusments += nTetrahedrons * ElementLAC<LinearLagrangeBasis>::N_LOCAL_MATRIX_ELEMENTS;
                interiorCrossAdjusments += nInteriorFaces * FaceLAC<LinearLagrangeBasis>::N_LOCAL_MATRIX_ELEMENTS;
                volumeDOFsStartIndex += nVolumeDOFs;
            }

            Eigen::Index startIndexes[2];
            for (unsigned int i = 0; i < nNonconformInterfaces; ++i)
            {
                startIndexes[0] = regionsDOFsStartIndexes[nonconformInterfaces[i].regionsIndexes[0]];
                startIndexes[1] = regionsDOFsStartIndexes[nonconformInterfaces[i].regionsIndexes[1]];
                tripletIt = computeAdjusmentsTriplets(nonconformCrossAdjusments[i],
                    interfacesFragmentsCount[i],
                    tetBaseFacesIndexes + surfacesFacesStartIndexes[nonconformInterfaces[i].sideIndexes[0]],
                    tetBaseFacesIndexes + surfacesFacesStartIndexes[nonconformInterfaces[i].sideIndexes[1]],
                    interfacesFragmentsTrianglesIndexes[i],
                    LinearLagrangeBasis::N_FUNCTIONS,
                    startIndexes,
                    tripletIt);
            }

        }
	}
}