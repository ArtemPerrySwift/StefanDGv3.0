#ifndef NO_REPEAT
#include "ElementCalculator.h"
#include "CoordinatesFunctions.h"
#include "StefanTask.h"
#include <gmsh.h>
#endif

namespace DG
{
    namespace ElementsAdjusments
    {
#ifndef INITIAL 
        const uint8_t ELEMENTS_TAGS_BUFFER_MAX_SIZE = 10;

        void computePreviousSolutionValues(const Solution& previousSolution,
            const LocalCoordinates3D* localPointIt,
            const double jacobian[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            const Coordinates tetrahedronStartPoint,
            double bufferTranspJacobian[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            size_t elementsTagsBuffer[ELEMENTS_TAGS_BUFFER_MAX_SIZE],
            Coordinates tetrahedronNodes[constants::tetrahedron::N_NODES],
            double* initlialConditionValueIt)
        {
            size_t* elementsTags = elementsTagsBuffer;
            uint8_t nElementsMax = ELEMENTS_TAGS_BUFFER_MAX_SIZE;
            uint8_t nElements;

            size_t previousSolutionElementTag = *elementsTags;
            Coordinates point;
            LocalCoordinates3D localCoordinates;

            int entityTag;

            double jacobianMatrixBuffer[LocalCoordinates3D::COUNT * Coordinates::COUNT];

            for (uint8_t i = 0; i < NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps; ++i)
            {
                CoordinatesFunctions::translate(*localPointIt, tetrahedronStartPoint, jacobian, point);

                if (gmsh::model::mesh::get3DElementsByCoordinates(point.x, point.y, point.z, nElementsMax, elementsTags, &nElements))
                {
                    if (elementsTags != elementsTagsBuffer)
                    {
                        free(elementsTags);
                    }
                    elementsTags = (size_t*)malloc(nElements * sizeof(size_t));
                    gmsh::model::mesh::get3DElementsByCoordinates(point.x, point.y, point.z, nElementsMax, elementsTags, &nElements);
                }

                double value = 0;

                if (*elementsTags != previousSolutionElementTag)
                {
                    gmsh::model::mesh::get3DElement(*elementsTags, (double*)tetrahedronNodes, &entityTag);
                    double det = CoordinatesFunctions::computeJacobianMatrix(tetrahedronNodes, jacobianMatrixBuffer);
                    CoordinatesFunctions::computeTranspLocalJacobianMatrix(jacobianMatrixBuffer, det, bufferTranspJacobian);
                    previousSolutionElementTag = *elementsTags;
                }

                Coordinates* basePoint = tetrahedronNodes;
                Coordinates pointsDiff = { point.x - basePoint->x, point.y - basePoint->y, point.z - basePoint->z };
                localCoordinates.u = bufferTranspJacobian[0] * pointsDiff.x + bufferTranspJacobian[3] * pointsDiff.y + bufferTranspJacobian[6] * pointsDiff.z;
                localCoordinates.v = bufferTranspJacobian[1] * pointsDiff.x + bufferTranspJacobian[4] * pointsDiff.y + bufferTranspJacobian[7] * pointsDiff.z;
                localCoordinates.w = bufferTranspJacobian[2] * pointsDiff.x + bufferTranspJacobian[5] * pointsDiff.y + bufferTranspJacobian[8] * pointsDiff.z;

                value = previousSolution.compute(*elementsTags, localCoordinates);

                for (uint8_t j = 1; j < nElements; ++j)
                {
                    gmsh::model::mesh::get3DElement(elementsTags[j], (double*)tetrahedronNodes, &entityTag);
                    double det = CoordinatesFunctions::computeJacobianMatrix(tetrahedronNodes, jacobianMatrixBuffer);
                    CoordinatesFunctions::computeTranspLocalJacobianMatrix(jacobianMatrixBuffer, det, bufferTranspJacobian);

                    Coordinates* basePoint = tetrahedronNodes;
                    Coordinates pointsDiff = { point.x - basePoint->x, point.y - basePoint->y, point.z - basePoint->z };
                    localCoordinates.u = bufferTranspJacobian[0] * pointsDiff.x + bufferTranspJacobian[1] * pointsDiff.y + bufferTranspJacobian[2] * pointsDiff.z;
                    localCoordinates.v = bufferTranspJacobian[3] * pointsDiff.x + bufferTranspJacobian[4] * pointsDiff.y + bufferTranspJacobian[5] * pointsDiff.z;
                    localCoordinates.w = bufferTranspJacobian[6] * pointsDiff.x + bufferTranspJacobian[7] * pointsDiff.y + bufferTranspJacobian[8] * pointsDiff.z;

                    value += previousSolution.compute(elementsTags[j], localCoordinates);
                }

                if (nElements > 1)
                {
                    value /= nElements;
                    previousSolutionElementTag = elementsTags[nElements - 1];
                }

                *initlialConditionValueIt = value;
                ++initlialConditionValueIt;
                ++localPointIt;
            }

            if (elementsTags != elementsTagsBuffer)
            {
                free(elementsTags);
            }
        }
#endif

#ifndef NO_REPEAT
        template<size_t N_FUNCTIONS>
        static void computeTetrahedronAdjusments(const double* massMatrixElementIt,
            const double gamma,
            const double* stiffnessMatrixElementIt,
            const double lambda,
            const double* prevSolutionVectorElementIt,
#ifdef POWER_FUNCTION
            const double* powerVectorElementIt,
#endif
            const double determinant,
            double* bilinearAdjusmentIt,
            double* linearAdjusmentIt)
        {
#ifndef POWER_FUNCTION
            double multiplier = determinant * gamma;
#endif
            for (uint8_t i = 0; i < N_FUNCTIONS; ++i)
            {
#ifdef POWER_FUNCTION
                *linearAdjusmentIt = determinant * (*powerVectorElementIt + gamma * (*prevSolutionVectorElementIt));
#else
                *linearAdjusmentIt = multiplier * (*prevSolutionVectorElementIt);
#endif
                for (uint8_t j = 0; j < N_FUNCTIONS; ++j)
                {
                    *bilinearAdjusmentIt = determinant * (gamma * (*massMatrixElementIt) + lambda * (*stiffnessMatrixElementIt));

                    ++massMatrixElementIt;
                    ++stiffnessMatrixElementIt;
                    ++bilinearAdjusmentIt;
                }

#ifdef POWER_FUNCTION
                ++powerVectorElementIt;
#endif
                ++prevSolutionVectorElementIt;
                ++linearAdjusmentIt;
            }
        }

#ifdef POWER_FUNCTION
        static void computePowerValues(const LocalCoordinates3D* localPointIt,
            const double jacobian[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            const Coordinates tetrahedronStartPoint,
            double* powerValueIt)
        {
            Coordinates point;
            for (uint8_t i = 0; i < NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps; ++i)
            {
                CoordinatesFunctions::translate(*localPointIt, tetrahedronStartPoint, jacobian, point);
                *powerValueIt = StefanTask::powerFunction(point);
                ++powerValueIt;
                ++localPointIt;
            }
        }
#endif
#endif

#ifdef INITIAL     
        template<const MaterialPhase::State MATERIAL_STATE>
        static void computeInitialCondition(const LocalCoordinates3D* localPointIt,
            const double jacobian[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            const Coordinates tetrahedronStartPoint,
            double* initlialConditionValueIt)
        {
            Coordinates point;
            for (uint8_t i = 0; i < NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps; ++i)
            {
                CoordinatesFunctions::translate(*localPointIt, tetrahedronStartPoint, jacobian, point);
                *initlialConditionValueIt = StefanTask::initialCondition<MATERIAL_STATE>(point);
                ++initlialConditionValueIt;
                ++localPointIt;
            }
        }
#endif

        //const MaterialPhase::State MATERIAL_STATE = MaterialPhase::LIQUID;
#ifdef INITIAL 
        template<const MaterialPhase::State MATERIAL_STATE>
#endif
        void compute(const Coordinates nodes[],
            const size_t(*tetrahedronNodesIndexesIt)[constants::tetrahedron::N_NODES],
            const size_t nTetrahedrons,
            const double lambda,
            const double gamma,
#ifndef INITIAL 
            const Solution& solution,
#endif
            void* calculationMemoryBuffer,
            double* determinantIt,
            double(*transpLocalJacobianMatrixIt)[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            double (*initialXIt)[Basis::N_FUNCTIONS],
            double (*bilinearTetrahedronsAdjusmentsIt)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double (*linearTetrahedronsAdjusmentsIt)[Basis::N_FUNCTIONS])
        {
            const double* templateMassMatrix = ElementLAC<Basis>::getMassMatrix();
            double* stiffnessMatrix = (double*)calculationMemoryBuffer;
            double* localVector = stiffnessMatrix + ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

            double* initlialConditionValues = localVector + Basis::N_FUNCTIONS;

            const LocalCoordinates3D* localGradients = ElementLAC<Basis>::getIntegrationLocalGradients();
            Coordinates* gradients = (Coordinates*)(initlialConditionValues + NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps);

            const LLt* massSLAESolverPtr = ElementLAC<Basis>::getMassSLAESolverPtr();
            double jacobianMatrix[LocalCoordinates3D::COUNT * Coordinates::COUNT];

#ifndef INITIAL 
            double bufferTranspJacobianMatrix[LocalCoordinates3D::COUNT * Coordinates::COUNT];
            size_t elementTagsBuffer[ELEMENTS_TAGS_BUFFER_MAX_SIZE];
            *elementTagsBuffer = ~size_t(0);
            Coordinates tetrahedronNodesBuffer[constants::tetrahedron::N_NODES];
#endif

#ifdef POWER_FUNCTION
            double powerVector[Basis::N_FUNCTIONS];
#endif
            for (size_t i = 0; i < nTetrahedrons; ++i)
            {
                double det = CoordinatesFunctions::computeJacobianMatrix(nodes, *tetrahedronNodesIndexesIt, jacobianMatrix);
                *determinantIt = det;
                CoordinatesFunctions::computeTranspLocalJacobianMatrix(jacobianMatrix, det, *transpLocalJacobianMatrixIt);

                CoordinatesFunctions::translate(*transpLocalJacobianMatrixIt, localGradients, Basis::N_FUNCTIONS * NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps, gradients);
                ElementLAC<Basis>::computeStiffnessMatrix(gradients, stiffnessMatrix);
#ifdef INITIAL 
                computeInitialCondition<MATERIAL_STATE>(NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::localPoints, jacobianMatrix, nodes[**tetrahedronNodesIndexesIt], initlialConditionValues);
#else
                computePreviousSolutionValues(solution,
                    NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::localPoints,
                    jacobianMatrix,
                    nodes[**tetrahedronNodesIndexesIt],
                    bufferTranspJacobianMatrix,
                    elementTagsBuffer,
                    tetrahedronNodesBuffer,
                    initlialConditionValues);
#endif
                ElementLAC<Basis>::computePowerVector(initlialConditionValues, localVector);
                massSLAESolverPtr->solve(localVector, *initialXIt);

#ifdef POWER_FUNCTION
                double* powerValues = initlialConditionValues;
                computePowerValues(NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::localPoints, jacobianMatrix, nodes[**tetrahedronNodesIndexesIt], powerValues);
                ElementLAC<Basis>::computePowerVector(powerValues, powerVector);

                computeTetrahedronAdjusments<Basis::N_FUNCTIONS>(templateMassMatrix,
                    gamma,
                    stiffnessMatrix,
                    lambda,
                    localVector,
                    powerVector,
                    det,
                    *bilinearTetrahedronsAdjusmentsIt,
                    *linearTetrahedronsAdjusmentsIt);

#else
                computeTetrahedronAdjusments<Basis::N_FUNCTIONS>(templateMassMatrix,
                    gamma,
                    stiffnessMatrix,
                    lambda,
                    localVector,
                    det,
                    *bilinearTetrahedronsAdjusmentsIt,
                    *linearTetrahedronsAdjusmentsIt);
#endif

                ++initialXIt;
                ++determinantIt;
                ++transpLocalJacobianMatrixIt;

                ++bilinearTetrahedronsAdjusmentsIt;
                ++linearTetrahedronsAdjusmentsIt;

                ++tetrahedronNodesIndexesIt;
            }
        }

#ifdef INITIAL 
        template void compute<MaterialPhase::LIQUID>(const Coordinates nodes[],
            const size_t(*tetrahedronNodesIndexesIt)[constants::tetrahedron::N_NODES],
            const size_t nTetrahedrons,
            const double lambda,
            const double gamma,
            void* calculationMemoryBuffer,
            double* determinantIt,
            double(*transpLocalJacobianMatrixIt)[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            double (*initialXIt)[Basis::N_FUNCTIONS],
            double (*bilinearTetrahedronsAdjusmentsIt)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double (*linearTetrahedronsAdjusmentsIt)[Basis::N_FUNCTIONS]);

        template void compute<MaterialPhase::SOLID>(const Coordinates nodes[],
            const size_t(*tetrahedronNodesIndexesIt)[constants::tetrahedron::N_NODES],
            const size_t nTetrahedrons,
            const double lambda,
            const double gamma,
            void* calculationMemoryBuffer,
            double* determinantIt,
            double(*transpLocalJacobianMatrixIt)[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            double (*initialXIt)[Basis::N_FUNCTIONS],
            double (*bilinearTetrahedronsAdjusmentsIt)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double (*linearTetrahedronsAdjusmentsIt)[Basis::N_FUNCTIONS]);
#endif

        /*
        void processTetrahedrons(const Coordinates nodes[],
            const size_t(*tetrahedronNodesIndexesIt)[constants::tetrahedron::N_NODES],
            const size_t nTetrahedrons,
            const double lambda,
            const double gamma,
            const Solution& solution,
            void* calculationMemoryBuffer,
            double(*transptranspLocalJacobianMatrixIt)[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            double (*initialXIt)[Basis::N_FUNCTIONS],
            double (*bilinearTetrahedronsAdjusmentsIt)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double (*linearTetrahedronsAdjusmentsIt)[Basis::N_FUNCTIONS])
        {
            const double* templateMassMatrix = ElementLAC<Basis>::getMassMatrix();
            double* stiffnessMatrix = (double*)calculationMemoryBuffer;
            double* localVector = stiffnessMatrix + ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

            double* initlialConditionValues = localVector + Basis::N_FUNCTIONS;

            const LocalCoordinates3D* localGradients = ElementLAC<Basis>::getIntegrationLocalGradients();
            Coordinates* gradients = (Coordinates*)(initlialConditionValues + NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps);

            const LLt* massSLAESolverPtr = ElementLAC<Basis>::getMassSLAESolverPtr();
            double jacobianMatrix[LocalCoordinates3D::COUNT * Coordinates::COUNT];

            double bufferTranspJacobianMatrix[LocalCoordinates3D::COUNT * Coordinates::COUNT];
            size_t elementTagsBuffer[ELEMENTS_TAGS_BUFFER_MAX_SIZE];
            *elementTagsBuffer = ~size_t(0);
            Coordinates tetrahedronNodesBuffer[constants::tetrahedron::N_NODES];

    #if POWER_FUNCTION
            double powerVector[Basis::N_FUNCTIONS];
    #endif

            for (size_t i = 0; i < nTetrahedrons; ++i)
            {
                double det = CoordinatesFunctions::computeJacobianMatrix(nodes, *tetrahedronNodesIndexesIt, jacobianMatrix);
                CoordinatesFunctions::computeTranspLocalJacobianMatrix(jacobianMatrix, det, *transptranspLocalJacobianMatrixIt);

                CoordinatesFunctions::translate(*transptranspLocalJacobianMatrixIt, localGradients, Basis::N_FUNCTIONS * NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps, gradients);
                ElementLAC<Basis>::computeStiffnessMatrix(gradients, stiffnessMatrix);

                computePreviousSolutionValues(solution,
                    NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::localPoints,
                    jacobianMatrix,
                    nodes[**tetrahedronNodesIndexesIt],
                    bufferTranspJacobianMatrix,
                    elementTagsBuffer,
                    tetrahedronNodesBuffer,
                    initlialConditionValues);

                ElementLAC<Basis>::computePowerVector(initlialConditionValues, localVector);
                massSLAESolverPtr->solve(localVector, *initialXIt);

    #if POWER_FUNCTION
                double* powerValues = initlialConditionValues;
                computePowerValues(NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::localPoints, jacobianMatrix, nodes[**tetrahedronNodesIndexesIt], powerValues);
                ElementLAC<Basis>::computePowerVector(powerValues, powerVector);

                for (uint8_t j = 0; j < Basis::N_FUNCTIONS; ++j)
                {
                    localVector[j] += powerVector[j];
                }

    #endif
                computeTetrahedronAdjusments<Basis::N_FUNCTIONS>(templateMassMatrix,
                    gamma,
                    stiffnessMatrix,
                    lambda,
                    localVector,
                    det,
                    *bilinearTetrahedronsAdjusmentsIt,
                    *linearTetrahedronsAdjusmentsIt);

                ++initialXIt;
                ++transptranspLocalJacobianMatrixIt;

                ++bilinearTetrahedronsAdjusmentsIt;
                ++linearTetrahedronsAdjusmentsIt;

                ++tetrahedronNodesIndexesIt;

            }
        }
        */
    }
}

#ifndef NO_REPEAT
#define NO_REPEAT
#define INITIAL
#include __FILE__
#endif