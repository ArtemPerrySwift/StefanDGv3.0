#pragma once
#include "MaterialPhase.h"
#include "Coordinates.h"
#include "GeometryConstants.h"
#include "Bases.h"
#include "ElementLAC.h"
#include "Solution.h"

namespace DG
{
    using Basis = LinearLagrangeBasis;
    namespace ElementsAdjusments
    {
        template<const MaterialPhase::State MATERIAL_STATE>
        void compute(const Coordinates nodes[],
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

        void compute(const Coordinates nodes[],
            const size_t(*tetrahedronNodesIndexesIt)[constants::tetrahedron::N_NODES],
            const size_t nTetrahedrons,
            const double lambda,
            const double gamma,
            const Solution& solution,
            void* calculationMemoryBuffer,
            double* determinantIt,
            double(*transptranspLocalJacobianMatrixIt)[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            double (*initialXIt)[Basis::N_FUNCTIONS],
            double (*bilinearTetrahedronsAdjusmentsIt)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double (*linearTetrahedronsAdjusmentsIt)[Basis::N_FUNCTIONS]);
    }
}
