#include "InteriorCalculator.h"
#include "CoordinatesFunctions.h"
#include "NodesFunctions.h"
#include <cmath>
#include <memory>

namespace DG
{
    template<uint8_t N_FUNCTIONS>
    static void addInteriorFaceAdjusments(const double* flowMatrixElementIt, const double* massMatrixElementIt, const double penaltyCoeff, const double detLambdaCoeff, double* adjusmentIt)
    {
        double* ijAdjusmentPtr;
        double* jiAdjusmentPtr;
        for (uint8_t i = 0; i < N_FUNCTIONS; ++i)
        {
            massMatrixElementIt += i;
            *adjusmentIt += detLambdaCoeff * (-(*flowMatrixElementIt) + penaltyCoeff * (*massMatrixElementIt));

            ijAdjusmentPtr = adjusmentIt;
            jiAdjusmentPtr = adjusmentIt;

            const double* ijFlowMatrixElementPtr = flowMatrixElementIt;
            const double* jiFlowMatrixElementPtr = flowMatrixElementIt;
            for (uint8_t j = i + 1; j < N_FUNCTIONS; ++j)
            {
                ++massMatrixElementIt;

                ++ijAdjusmentPtr;
                jiAdjusmentPtr += N_FUNCTIONS;

                ++ijFlowMatrixElementPtr;
                jiFlowMatrixElementPtr += N_FUNCTIONS;

                double adjuement = detLambdaCoeff * (-(*ijFlowMatrixElementPtr + *jiFlowMatrixElementPtr) / 2.0 + penaltyCoeff * (*massMatrixElementIt));
                *ijAdjusmentPtr += adjuement;
                *jiAdjusmentPtr += adjuement;
            }

            ++massMatrixElementIt;
            flowMatrixElementIt += N_FUNCTIONS + 1;
            adjusmentIt += N_FUNCTIONS + 1;
        }
    }

    template<uint8_t N_FUNCTIONS>
    void computeInteriorFaceCrossAdjusmets(const double* crossFlowMatrix1ElementIt,
                                           const double* crossFlowMatrix2ElementIt,
                                           const double* massMatrixElementIt,
                                           const double penaltyCoeff,
                                           const double detLambdaCoeff,
                                           double* adjusmentIt)
    {
        double* adj = adjusmentIt;
        for (uint8_t i = 0; i < N_FUNCTIONS; ++i)
        {
            const double* jiFlowMatrix2ElementPtr = crossFlowMatrix2ElementIt;
            for (uint8_t j = 0; j < N_FUNCTIONS; ++j)
            {
                *adjusmentIt = detLambdaCoeff * ((*crossFlowMatrix1ElementIt + *jiFlowMatrix2ElementPtr) / 2.0 - penaltyCoeff * (*massMatrixElementIt));

                ++adjusmentIt;
                ++massMatrixElementIt;
                ++crossFlowMatrix1ElementIt;
                jiFlowMatrix2ElementPtr += N_FUNCTIONS;
            }

            ++crossFlowMatrix2ElementIt;
        }
    }

    template<uint8_t N_FUNCTIONS>
    void addInteriorFaceCrossAdjusmets(const double* crossFlowMatrix1ElementIt,
                                       const double* crossFlowMatrix2ElementIt,
                                       const double* massMatrixElementIt,
                                       const double penaltyCoeff,
                                       const double detLambdaCoeff,
                                       double* adjusmentIt)
    {
        for (uint8_t i = 0; i < N_FUNCTIONS; ++i)
        {
            const double* jiFlowMatrix2ElementPtr = crossFlowMatrix2ElementIt;
            for (uint8_t j = 0; j < N_FUNCTIONS; ++j)
            {
                *adjusmentIt += detLambdaCoeff * ((*crossFlowMatrix1ElementIt + *jiFlowMatrix2ElementPtr) / 2.0 - penaltyCoeff * (*massMatrixElementIt));

                ++massMatrixElementIt;
                ++crossFlowMatrix1ElementIt;
                jiFlowMatrix2ElementPtr += N_FUNCTIONS;
                ++adjusmentIt;
            }

            ++crossFlowMatrix2ElementIt;
        }
    }

    template<uint8_t N_FUNCTIONS>
    void addFlowMatrixies(const double* flowMatrixElementIt, const double determinant, double* sumFlowMatrix)
    {
        double* ijAdjusmentPtr;
        double* jiAdjusmentPtr;
        for (uint8_t i = 0; i < N_FUNCTIONS; ++i)
        {
            *sumFlowMatrix += determinant * 2 * (*flowMatrixElementIt);

            ijAdjusmentPtr = sumFlowMatrix;
            jiAdjusmentPtr = sumFlowMatrix;

            const double* ijFlowMatrixElementPtr = flowMatrixElementIt;
            const double* jiFlowMatrixElementPtr = flowMatrixElementIt;
            for (uint8_t j = i + 1; j < N_FUNCTIONS; ++j)
            {
                ++ijAdjusmentPtr;
                jiAdjusmentPtr += N_FUNCTIONS;

                ++ijFlowMatrixElementPtr;
                jiFlowMatrixElementPtr += N_FUNCTIONS;

                double adjuement = determinant * (*ijFlowMatrixElementPtr + *jiFlowMatrixElementPtr);
                *ijAdjusmentPtr += adjuement;
                *jiAdjusmentPtr += adjuement;
            }

            flowMatrixElementIt += N_FUNCTIONS + 1;
            sumFlowMatrix += N_FUNCTIONS + 1;
        }
    }

    template<uint8_t N_FUNCTIONS>
    void addMassSymmetricMatrix(const double* localMassMatrixElementIt, const double determinant, double* massMatrix)
    {
        double* ijAdjusmentPtr;
        double* jiAdjusmentPtr;
        for (uint8_t i = 0; i < N_FUNCTIONS; ++i)
        {
            localMassMatrixElementIt += i;
            *massMatrix += determinant * (*localMassMatrixElementIt);

            ijAdjusmentPtr = massMatrix;
            jiAdjusmentPtr = massMatrix;

            for (uint8_t j = i + 1; j < N_FUNCTIONS; ++j)
            {
                ++localMassMatrixElementIt;

                ++ijAdjusmentPtr;
                jiAdjusmentPtr += N_FUNCTIONS;

                double adjuement = determinant * (*localMassMatrixElementIt);
                *ijAdjusmentPtr += adjuement;
                *jiAdjusmentPtr += adjuement;
            }

            ++localMassMatrixElementIt;
            massMatrix += N_FUNCTIONS + 1;
        }
    }

    template<uint8_t N_FUNCTIONS>
    void addCrossFlowMatrixies(const double* crossFlowMatrix1ElementIt,
        const double* crossFlowMatrix2ElementIt,
        const double determinant,
        double* sumCrossFlowMatrixIt)
    {
        for (uint8_t i = 0; i < N_FUNCTIONS; ++i)
        {
            const double* jiFlowMatrix2ElementPtr = crossFlowMatrix2ElementIt;
            for (uint8_t j = 0; j < N_FUNCTIONS; ++j)
            {
                *sumCrossFlowMatrixIt = determinant * (*crossFlowMatrix1ElementIt + *jiFlowMatrix2ElementPtr);

                ++sumCrossFlowMatrixIt;
                ++crossFlowMatrix1ElementIt;
                jiFlowMatrix2ElementPtr += N_FUNCTIONS;
            }

            ++crossFlowMatrix2ElementIt;
        }
    }

    template<uint8_t N_FUNCTIONS>
    void addMassMatrix(const double* localMassMatrixElementIt, const double determinant, double* massMatrix)
    {
        const uint16_t MATRIX_ELEMENTS_COUNT = N_FUNCTIONS * N_FUNCTIONS;
        for (uint8_t i = 0; i < MATRIX_ELEMENTS_COUNT; ++i)
        {
            *massMatrix = determinant * (*localMassMatrixElementIt);
            ++localMassMatrixElementIt;
            ++massMatrix;
        }
    }


    static void addInteriorFaceAdjusments(const uint8_t localIndex,
                                          const double commonMultiplier,
                                          const double penalty,
                                          const Coordinates& unitNormal,
                                          const double transpLocalJacobianMatrix[LocalCoordinates3D::COUNT * Coordinates::COUNT],
                                          Coordinates gradients[FaceLAC<Basis>::N_BASIS_VALUES],
                                          double flowMatrix[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
                                          double normalDerivatives[FaceLAC<Basis>::N_BASIS_VALUES],
                                          double bilinearAdjusments[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])
    {
        double facePenalty = penalty /*/ geom_funct::computeTriangleDiametr(transpMatrixies_[iTriangle], determinant)*/;

        CoordinatesFunctions::translate(transpLocalJacobianMatrix, FaceLAC<Basis>::getLocalGradientsByFace()[localIndex], FaceLAC<Basis>::N_BASIS_VALUES, gradients);

        CoordinatesFunctions::coomputeDirectionalDerivative(gradients, FaceLAC<Basis>::N_BASIS_VALUES, unitNormal, normalDerivatives);

        FaceLAC<Basis>::computeFlowMatrix(localIndex, normalDerivatives, flowMatrix);
        addInteriorFaceAdjusments<Basis::N_FUNCTIONS>(flowMatrix, FaceLAC<Basis>::getMassMatrixies()[localIndex], facePenalty, commonMultiplier, bilinearAdjusments);
    }

    void processInteriorFaces(const size_t* faceIndexesSide1It,
                              const size_t* faceIndexesSide2It,
                              const size_t nInteriorFaces,
                              const double lambda,
                              const double penalty,
                              const Coordinates nodes[],
                              const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
                              const double tetrahedronsDeterminants[],
                              const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
                              void* calculationBuffer,
                              double (*crossAdjusmentsIt)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
                              double bilinearTetrahedronsAdjusmentsSide1[][ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
                              double bilinearTetrahedronsAdjusmentsSide2[][ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])
    {
        const double* const* massMatrixByFace = FaceLAC<Basis>::getMassMatrixies();
        const double (*crossMassMatrixies)[constants::tetrahedron::N_FACES][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS] = FaceLAC<Basis>::getCrossMassMatrixies();

        const LocalCoordinates3D(*gradientsByFace)[FaceLAC<Basis>::N_BASIS_VALUES] = FaceLAC<Basis>::getLocalGradientsByFace();

        double* flowMatrix = (double*)calculationBuffer;
        double* crossMassMatrix = flowMatrix + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
        double* crossFlowMatrix1 = crossMassMatrix + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
        double* crossFlowMatrix2 = crossFlowMatrix1 + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
        double* normalDerivatives = crossFlowMatrix2 + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
        double* basisValues = normalDerivatives + FaceLAC<Basis>::N_BASIS_VALUES;

        Coordinates* gradients = (Coordinates*)(basisValues + FaceLAC<Basis>::N_BASIS_VALUES);
        Coordinates normal;

        size_t facesNodes[2][constants::triangle::N_NODES];

        for (size_t faceIndex = 0; faceIndex < nInteriorFaces; ++faceIndex)
        {
            //double facePenalty = penalty /*/ geom_funct::computeTriangleDiametr(*transpMatrixiesIt, determinant); ++transpMatrixiesIt*/;

            size_t elementIndex0 = *faceIndexesSide1It >> 2;
            uint8_t localIndex0 = *faceIndexesSide1It & 3;

            size_t elementIndex1 = *faceIndexesSide2It >> 2;
            uint8_t localIndex1 = *faceIndexesSide2It & 3;


            NodesFunctions::extractFaceNodesTags(localIndex0, tetrahedronsNodesTags[elementIndex0], facesNodes[0]);
            CoordinatesFunctions::computeNormal(nodes, facesNodes[0], normal);

            double det = sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
            //double facePenalty = penalty * 3 * det * (tetrahedronsDeterminants[elementIndex0] + tetrahedronsDeterminants[elementIndex1]) / ( 2 * tetrahedronsDeterminants[elementIndex0] * tetrahedronsDeterminants[elementIndex1]);
            double facePenalty = penalty * det * (tetrahedronsDeterminants[elementIndex0] + tetrahedronsDeterminants[elementIndex1]) / (2 * tetrahedronsDeterminants[elementIndex0] * tetrahedronsDeterminants[elementIndex1]);
           // printf("Working penalty = %lf; Average Harmonic penalty = %lf; \n", penalty / det, facePenalty);
            //printf("Square = %lf; ortogonal harmonic height = %lf;\n", det / 2, 2 * tetrahedronsDeterminants[elementIndex0] * tetrahedronsDeterminants[elementIndex1] / ((tetrahedronsDeterminants[elementIndex0] + tetrahedronsDeterminants[elementIndex1]) * det));
            //printf("Ortogonal height 1 = %lf; Ortogonal height 2 = %lf;\n \n", tetrahedronsDeterminants[elementIndex0] / det, tetrahedronsDeterminants[elementIndex1] / det);
            //double facePenalty = penalty / sqrt(det);
            //double facePenalty = penalty / det;

            normal.x /= det;
            normal.y /= det;
            normal.z /= det;

            double commonMultiplier = det * lambda;

            addInteriorFaceAdjusments(localIndex0,
                commonMultiplier,
                facePenalty,
                normal,
                transpLocalJacobianMatrix[elementIndex0],
                gradients,
                flowMatrix,
                normalDerivatives,
                bilinearTetrahedronsAdjusmentsSide1[elementIndex0]);


            NodesFunctions::extractFaceNodesTags(localIndex1, tetrahedronsNodesTags[elementIndex1], facesNodes[1]);
            uint8_t changingIndexes = NodesFunctions::computeChangingIndexes(facesNodes[0], facesNodes[1]);
            if (changingIndexes != 0)
            {
                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::changeValuesOrder(normalDerivatives, Basis::N_FUNCTIONS, changingIndexes);
            }

            FaceLAC<Basis>::computeFlowMatrix(localIndex1, normalDerivatives, crossFlowMatrix1);

            normal.x = -normal.x;
            normal.y = -normal.y;
            normal.z = -normal.z;

            addInteriorFaceAdjusments(localIndex1,
                commonMultiplier,
                facePenalty,
                normal,
                transpLocalJacobianMatrix[elementIndex1],
                gradients,
                flowMatrix,
                normalDerivatives,
                bilinearTetrahedronsAdjusmentsSide2[elementIndex1]);

            changingIndexes = NodesFunctions::computeChangingIndexes(facesNodes[1], facesNodes[0]);
            if (changingIndexes != 0)
            {
                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::changeValuesOrder(normalDerivatives, Basis::N_FUNCTIONS, changingIndexes);
                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::changeValuesOrder(FaceLAC<Basis>::getValuesByFace()[localIndex1], Basis::N_FUNCTIONS, changingIndexes, basisValues);
                FaceLAC<Basis>::computeBilinearMatrix(FaceLAC<Basis>::getValuesByFace()[localIndex0], basisValues, crossMassMatrix);
            }

            FaceLAC<Basis>::computeFlowMatrix(localIndex0, normalDerivatives, crossFlowMatrix2);

            computeInteriorFaceCrossAdjusmets<Basis::N_FUNCTIONS>(crossFlowMatrix2,
                crossFlowMatrix1,
                crossMassMatrix,
                facePenalty,
                commonMultiplier,
                *crossAdjusmentsIt);

            ++crossAdjusmentsIt;
            ++faceIndexesSide1It;
            ++faceIndexesSide2It;

        }
    }


    void processFacesOnPlaneInterface(const size_t* faceIndexesSide1It,
                                      const size_t* faceIndexesSide2It,
                                      const size_t nInteriorFaces,
                                      const double lambda,
                                      const double penalty,
                                      const Coordinates nodes[],
                                      const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
                                      const double tetrahedronsDeterminants[],
                                      const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
                                      void* calculationBuffer,
                                      double (*crossAdjusmentsIt)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
                                      double bilinearTetrahedronsAdjusmentsSide1[][ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
                                      double bilinearTetrahedronsAdjusmentsSide2[][ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])
    {
        if (nInteriorFaces == 0)
        {
            return;
        }

        const double* const* massMatrixByFace = FaceLAC<Basis>::getMassMatrixies();
        const double (*crossMassMatrixies)[constants::tetrahedron::N_FACES][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS] = FaceLAC<Basis>::getCrossMassMatrixies();

        const LocalCoordinates3D(*gradientsByFace)[FaceLAC<Basis>::N_BASIS_VALUES] = FaceLAC<Basis>::getLocalGradientsByFace();

        double* flowMatrix = (double*)calculationBuffer;
        double* crossFlowMatrix1 = flowMatrix + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
        double* crossFlowMatrix2 = crossFlowMatrix1 + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
        double* normalDerivatives = crossFlowMatrix2 + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

        Coordinates* gradients = (Coordinates*)(normalDerivatives + FaceLAC<Basis>::N_BASIS_VALUES);

        size_t facesNodes[2][constants::triangle::N_NODES];
        Coordinates normal, unitNormal, reverseUnitNormal;

        NodesFunctions::extractFaceNodesTags(*faceIndexesSide1It & 3, tetrahedronsNodesTags[*faceIndexesSide1It >> 2], facesNodes[0]);
        CoordinatesFunctions::computeNormal(nodes, facesNodes[0], normal);

        double det = sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);

        unitNormal.x = normal.x / det;
        unitNormal.y = normal.x / det;
        unitNormal.z = normal.x / det;

        reverseUnitNormal.x = -unitNormal.x;
        reverseUnitNormal.y = -unitNormal.y;
        reverseUnitNormal.z = -unitNormal.z;

        for (size_t faceIndex = 0; faceIndex < nInteriorFaces; ++faceIndex)
        {
            //double facePenalty = penalty /*/ geom_funct::computeTriangleDiametr(*transpMatrixiesIt, determinant); ++transpMatrixiesIt*/;

            size_t elementIndex0 = *faceIndexesSide1It >> 2;
            uint8_t localIndex0 = *faceIndexesSide1It & 3;

            size_t elementIndex1 = *faceIndexesSide2It >> 2;
            uint8_t localIndex1 = *faceIndexesSide2It & 3;

            NodesFunctions::extractFaceNodesTags(localIndex0, tetrahedronsNodesTags[elementIndex0], facesNodes[0]);
            CoordinatesFunctions::computeNormal(nodes, facesNodes[0], normal);
            det = sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
            double facePenalty = penalty * 6 * det / (tetrahedronsDeterminants[elementIndex0] + tetrahedronsDeterminants[elementIndex1]);


            double commonMultiplier = det * lambda;

            addInteriorFaceAdjusments(localIndex0,
                commonMultiplier,
                facePenalty,
                unitNormal,
                transpLocalJacobianMatrix[elementIndex0],
                gradients,
                flowMatrix,
                normalDerivatives,
                bilinearTetrahedronsAdjusmentsSide1[elementIndex0]);

            NodesFunctions::extractFaceNodesTags(localIndex1, tetrahedronsNodesTags[elementIndex1], facesNodes[1]);
            uint8_t changingIndexes = NodesFunctions::computeChangingIndexes(facesNodes[1], facesNodes[0]);
            if (changingIndexes != 0)
            {
                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::changeValuesOrder(normalDerivatives, Basis::N_FUNCTIONS, changingIndexes);
            }


            FaceLAC<Basis>::computeFlowMatrix(localIndex1, normalDerivatives, crossFlowMatrix1);

            addInteriorFaceAdjusments(localIndex1,
                commonMultiplier,
                facePenalty,
                reverseUnitNormal,
                transpLocalJacobianMatrix[elementIndex1],
                gradients,
                flowMatrix,
                normalDerivatives,
                bilinearTetrahedronsAdjusmentsSide2[elementIndex1]);

            changingIndexes = NodesFunctions::computeChangingIndexes(facesNodes[0], facesNodes[1]);
            if (changingIndexes != 0)
            {
                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::changeValuesOrder(normalDerivatives, Basis::N_FUNCTIONS, changingIndexes);
            }

            FaceLAC<Basis>::computeFlowMatrix(localIndex0, normalDerivatives, crossFlowMatrix2);

            computeInteriorFaceCrossAdjusmets<Basis::N_FUNCTIONS>(crossFlowMatrix2,
                crossFlowMatrix1,
                crossMassMatrixies[localIndex0][localIndex1],
                facePenalty,
                commonMultiplier,
                *crossAdjusmentsIt);

            ++crossAdjusmentsIt;
            ++faceIndexesSide1It;
            ++faceIndexesSide2It;
        }
    }

    static void addInteriorFaceFragmentAdjusments(const double commonMultiplier,
                                                  const double penalty,
                                                  const Coordinates& unitNormal,
                                                  const double transpLocalJacobianMatrix[LocalCoordinates3D::COUNT * Coordinates::COUNT],
                                                  const double basisValues[],
                                                  const LocalCoordinates3D localGradients[],
                                                  Coordinates gradients[FaceLAC<Basis>::N_BASIS_VALUES],
                                                  double flowMatrix[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
                                                  double massMatrix[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
                                                  double normalDerivatives[FaceLAC<Basis>::N_BASIS_VALUES],
                                                  double bilinearAdjusments[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])
    {
        double facePenalty = penalty /*/ geom_funct::computeTriangleDiametr(transpMatrixies_[iTriangle], determinant)*/;

        CoordinatesFunctions::translate(transpLocalJacobianMatrix, localGradients, FaceLAC<Basis>::N_BASIS_VALUES, gradients);

        CoordinatesFunctions::coomputeDirectionalDerivative(gradients, FaceLAC<Basis>::N_BASIS_VALUES, unitNormal, normalDerivatives);

        FaceLAC<Basis>::computeBilinearMatrix(basisValues, basisValues, massMatrix);
        FaceLAC<Basis>::computeBilinearMatrix(basisValues, normalDerivatives, flowMatrix);

        addInteriorFaceAdjusments<Basis::N_FUNCTIONS>(flowMatrix, massMatrix, facePenalty, commonMultiplier, bilinearAdjusments);
    }


    void processFacesOnNonconformInterface(const size_t faceIndexesSide1[],
                                           const size_t faceIndexesSide2[],
                                           const unsigned int* fragmentFaceSurfaceIndexSide1It,
                                           const unsigned int* fragmentFaceSurfaceIndexSide2It,
                                           const size_t nFragments,
                                           const size_t* fragmentsTrianglesStartIndexIt,
                                           const Coordinates fragmentsModelsNodes[],
                                           const size_t(*triangleNodesTagsIt)[constants::triangle::N_NODES],
                                           const Coordinates nodes[],
                                           const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
                                           const double tetrahedronsDeterminants[],
                                           const double transpLocalJacobianMatrixes[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
                                           const double lambda,
                                           const double penalty,
                                           void* calculationBuffer,
                                           double (*crossAdjusmentsIt)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
                                           double bilinearTetrahedronsAdjusmentsSide1[][ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
                                           double bilinearTetrahedronsAdjusmentsSide2[][ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])
    {
        if (nFragments == 0)
        {
            return;
        }

        const LocalCoordinates3D(*gradientsByFace)[FaceLAC<Basis>::N_BASIS_VALUES] = FaceLAC<Basis>::getLocalGradientsByFace();

        double* flowMatrix = (double*)calculationBuffer;
        double* massMatrix = flowMatrix + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
        double* crossMatrix = massMatrix + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

        double* crossFlowMatrixes[2] = { crossMatrix + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS,  crossMatrix + 2 * FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS };
        double* sidesBilinearAdjusments[2] = { crossFlowMatrixes[1] + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS, crossFlowMatrixes[1] + 2 * FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS };

        LocalCoordinates2D* localPoints = (LocalCoordinates2D*)(sidesBilinearAdjusments[1] + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS);
        Coordinates* gradients = (Coordinates*)(localPoints + NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps);
        LocalCoordinates3D* localGradients = (LocalCoordinates3D*)(gradients + FaceLAC<Basis>::N_BASIS_VALUES);

        double* basisValues[2];
        basisValues[0] = (double*)(localGradients + FaceLAC<Basis>::N_BASIS_VALUES);
        basisValues[1] = basisValues[0] + FaceLAC<Basis>::N_BASIS_VALUES;

        double* normalDerivatives[2];
        normalDerivatives[0] = basisValues[1] + FaceLAC<Basis>::N_BASIS_VALUES;
        normalDerivatives[1] = normalDerivatives[0] + FaceLAC<Basis>::N_BASIS_VALUES;

        double* sidesMassMatrixies[2];
        sidesMassMatrixies[0] = normalDerivatives[1] + FaceLAC<Basis>::N_BASIS_VALUES;
        sidesMassMatrixies[1] = sidesMassMatrixies[0] + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

        double* sidesSumFlowMatrixies[2];
        sidesSumFlowMatrixies[0] = sidesMassMatrixies[1] + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
        sidesSumFlowMatrixies[1] = sidesSumFlowMatrixies[0] + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

        double* crossSumFlowMatrix = sidesSumFlowMatrixies[1] + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
        double* crossMassMatrix = crossSumFlowMatrix + FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

        Coordinates unitNormals[2];
        double translMatrix[2][4];
        size_t faceNodes[2][constants::triangle::N_NODES];
        LocalCoordinates2D fragmentPointsLocalCoordinates[2][constants::triangle::N_NODES];
        size_t elementsIndexes[2] = { SIZE_MAX, SIZE_MAX };
        uint8_t localIndexes[2];
        Coordinates facesBasePoints[2];

        size_t faceIndex = faceIndexesSide1[*fragmentFaceSurfaceIndexSide1It];
        NodesFunctions::extractFaceNodesTags(faceIndex & 3, tetrahedronsNodesTags[faceIndex >> 2], faceNodes[0]);
        CoordinatesFunctions::computeNormal(nodes, faceNodes[0], unitNormals[0]);

        double det = (unitNormals->x * unitNormals->x + unitNormals->y * unitNormals->y + unitNormals->z * unitNormals->z);

        unitNormals->x /= sqrt(det);
        unitNormals->y /= sqrt(det);
        unitNormals->z /= sqrt(det);

        unitNormals[1].x = -unitNormals[0].x;
        unitNormals[1].y = -unitNormals[0].y;
        unitNormals[1].z = -unitNormals[0].z;

        void (*computeTransitionMatrix2D)(const Coordinates nodes[], const size_t * triangleNodeIndexIt, double transitionMatrix[4]);
        void (*translatePointsCoordinatesToLocal2D)(const Coordinates & basePoint,
            const Coordinates points[],
            const size_t pointsIndexes[constants::triangle::N_NODES],
            const double transitionMatrix[4],
            LocalCoordinates2D localCoordinates[constants::triangle::N_NODES]);

        if (unitNormals[0].x > unitNormals[0].y && unitNormals[0].x > unitNormals[0].z)
        {
            computeTransitionMatrix2D = CoordinatesFunctions::computeTransitionMatrix2DExcludeX;
            translatePointsCoordinatesToLocal2D = CoordinatesFunctions::translatePointsCoordinatesToLocal2DExcludeX;
        }
        else if (unitNormals[0].y > unitNormals[0].z)
        {
            computeTransitionMatrix2D = CoordinatesFunctions::computeTransitionMatrix2DExcludeY;
            translatePointsCoordinatesToLocal2D = CoordinatesFunctions::translatePointsCoordinatesToLocal2DExcludeY;
        }
        else
        {
            computeTransitionMatrix2D = CoordinatesFunctions::computeTransitionMatrix2DExcludeZ;
            translatePointsCoordinatesToLocal2D = CoordinatesFunctions::translatePointsCoordinatesToLocal2DExcludeZ;
        }

        for (size_t iFragment = 0, iTriangle = *fragmentsTrianglesStartIndexIt; iFragment < nFragments; ++iFragment)
        {
            ++fragmentsTrianglesStartIndexIt;
            const size_t triangleEndIndex = *fragmentsTrianglesStartIndexIt;

            faceIndex = faceIndexesSide1[*fragmentFaceSurfaceIndexSide1It];
            for (uint8_t i = 0; i < 2; ++i)
            {
                if (elementsIndexes[i] != (faceIndex >> 2))
                {
                    elementsIndexes[i] = faceIndex >> 2;
                    localIndexes[i] = faceIndex & 3;

                    NodesFunctions::extractFaceNodesTags(localIndexes[i], tetrahedronsNodesTags[elementsIndexes[i]], faceNodes[i]);

                    computeTransitionMatrix2D(nodes, faceNodes[i], translMatrix[i]);
                    facesBasePoints[i] = nodes[faceNodes[i][0]];
                }

                memset(sidesBilinearAdjusments[i], 0, ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS * sizeof(double));
                memset(sidesMassMatrixies[0], 0, ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS * sizeof(double));
                memset(sidesSumFlowMatrixies[0], 0, ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS * sizeof(double));
                faceIndex = faceIndexesSide2[*fragmentFaceSurfaceIndexSide2It];
            }

            memset(crossMatrix, 0, ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS * sizeof(double));
            memset(crossSumFlowMatrix, 0, ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS * sizeof(double));
            memset(crossMassMatrix, 0, ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS * sizeof(double));

            double detSum = 0.0;
            for (; iTriangle < triangleEndIndex; ++iTriangle)
            {
                double det = CoordinatesFunctions::computeTriangleDeterminant(fragmentsModelsNodes, *triangleNodesTagsIt);
                detSum += det;
                //double commonMultiplier = det * lambda;

                for (uint8_t i = 0; i < 2; ++i)
                {
                    translatePointsCoordinatesToLocal2D(facesBasePoints[i],
                        fragmentsModelsNodes,
                        *triangleNodesTagsIt,
                        translMatrix[i],
                        fragmentPointsLocalCoordinates[i]);
                    LocalCoordinates2D translCoefficients[2];
                    CoordinatesFunctions::computeTranslationCoefficients2D(fragmentPointsLocalCoordinates[i], translCoefficients);
                    CoordinatesFunctions::translateFragmentLocalPoints(fragmentPointsLocalCoordinates[i][0],
                        NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::localPoints,
                        NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps,
                        translCoefficients,
                        localPoints);


                    switch (localIndexes[i])
                    {
                    case 0:
                    {
                        Basis::computeOnFace0(localPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, basisValues[i]);
                        Basis::computeOnFace0(localPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, localGradients);
                        break;
                    }
                    case 1:
                    {
                        Basis::computeOnFace1(localPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, basisValues[i]);
                        Basis::computeOnFace1(localPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, localGradients);
                        break;
                    }
                    case 2:
                    {
                        Basis::computeOnFace2(localPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, basisValues[i]);
                        Basis::computeOnFace2(localPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, localGradients);
                        break;
                    }
                    case 3:
                    {
                        Basis::computeOnFace3(localPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, basisValues[i]);
                        Basis::computeOnFace3(localPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, localGradients);
                        break;
                    }
                    }


                    CoordinatesFunctions::translate(transpLocalJacobianMatrixes[elementsIndexes[i]], localGradients, FaceLAC<Basis>::N_BASIS_VALUES, gradients);
                    CoordinatesFunctions::coomputeDirectionalDerivative(gradients, FaceLAC<Basis>::N_BASIS_VALUES, unitNormals[i], normalDerivatives[i]);

                    FaceLAC<Basis>::computeBilinearMatrix(basisValues[i], basisValues[i], massMatrix);
                    FaceLAC<Basis>::computeBilinearMatrix(basisValues[i], normalDerivatives[i], flowMatrix);

                    addFlowMatrixies<Basis::N_FUNCTIONS>(flowMatrix, det, sidesSumFlowMatrixies[i]);
                    addMassSymmetricMatrix<Basis::N_FUNCTIONS>(massMatrix, det, sidesMassMatrixies[i]);
                    //addInteriorFaceAdjusments<Basis::N_FUNCTIONS>(flowMatrix, massMatrix, penalty, commonMultiplier, sidesBilinearAdjusments[i]);
                }

                FaceLAC<Basis>::computeBilinearMatrix(basisValues[1], normalDerivatives[0], crossFlowMatrixes[0]);
                FaceLAC<Basis>::computeBilinearMatrix(basisValues[0], normalDerivatives[1], crossFlowMatrixes[1]);
                FaceLAC<Basis>::computeBilinearMatrix(basisValues[0], basisValues[1], massMatrix);

                addCrossFlowMatrixies<Basis::N_FUNCTIONS>(crossFlowMatrixes[0], crossFlowMatrixes[1], det, crossSumFlowMatrix);
                addMassMatrix<Basis::N_FUNCTIONS>(massMatrix, det, crossMassMatrix);

                /*addInteriorFaceCrossAdjusmets<Basis::N_FUNCTIONS>(crossFlowMatrixes[1],
                    crossFlowMatrixes[0],
                    massMatrix,
                    penalty,
                    commonMultiplier,
                    crossMatrix);*/

                ++triangleNodesTagsIt;
            }

            double facePenalty = penalty * 6 * detSum / (tetrahedronsDeterminants[elementsIndexes[0]] + tetrahedronsDeterminants[elementsIndexes[1]]);
            double* side0BilinearAdjusments = sidesBilinearAdjusments[0];
            double* side1BilinearAdjusments = sidesBilinearAdjusments[1];

            double* side0GlobalBilinearAdjusments = bilinearTetrahedronsAdjusmentsSide1[elementsIndexes[0]];
            double* side1GlobalBilinearAdjusments = bilinearTetrahedronsAdjusmentsSide2[elementsIndexes[1]];
            double* crossGlobalAdjusments = *crossAdjusmentsIt;

            for (uint8_t i = 0; i < FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS; ++i)
            {
                side0GlobalBilinearAdjusments[i] += -lambda * sidesSumFlowMatrixies[0][i] + facePenalty * sidesMassMatrixies[0][i];
                side1GlobalBilinearAdjusments[i] += side1BilinearAdjusments[i];
                crossGlobalAdjusments[i] = crossMatrix[i];
            }

            ++crossAdjusmentsIt;
            ++fragmentFaceSurfaceIndexSide1It;
            ++fragmentFaceSurfaceIndexSide2It;
        }
    }
};