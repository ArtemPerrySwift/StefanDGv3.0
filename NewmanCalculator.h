#pragma once
#include "Coordinates.h"
#include "GeometryConstants.h"
#include "LocalCoordinates3D.h"
#include "LinearLagrangeBasis.h"
#include "FaceLAC.h"

namespace DG
{
    using Basis = LinearLagrangeBasis;
    namespace NewmanAdjusments
    {
        void compute(const size_t* baseFaceIndexesIt,
            const size_t nFaces,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            void* memoryBuffer,
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void compute(const size_t* baseFaceIndexesIt,
            const size_t* neigbourFaceIndexesIt,
            const size_t nFaces,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            void* memoryBuffer,
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS],
            double neighbourLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void compute(const size_t* baseFaceIndexesIt,
            const size_t nFaces,
            const double newmanValue,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void compute(const size_t* baseFaceIndexesIt,
            const size_t* neigbourFaceIndexesIt,
            const size_t nFaces,
            const double newmanValue,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS],
            double neighbourLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);
    }
}