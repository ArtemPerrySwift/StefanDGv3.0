#pragma once
#include "Coordinates.h"
#include "GeometryConstants.h"
#include "LocalCoordinates3D.h"
#include "LinearLagrangeBasis.h"
#include "FaceLAC.h"

namespace DG
{
    using Basis = LinearLagrangeBasis;

    namespace DirichletAdjusments
    {
        void computeOnPlane(
            const size_t* baseFaceIndexesIt,
            const size_t* neigbourFaceIndexesIt,
            const size_t nFaces,
            const double lambda,
            const double penalty,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const double tetrahedronsDeterminants[],
            const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            void* memoryBuffer,
            double baseBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS],
            double neigbourBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double neigbourLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void computeOnPlane(
            const size_t* baseFaceIndexesIt,
            const size_t* neigbourFaceIndexesIt,
            const size_t nFaces,
            const double lambda,
            const double penalty,
            const double conditionValue,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const double tetrahedronsDeterminants[],
            const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            void* memoryBuffer,
            double baseBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS],
            double neigbourBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double neigbourLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void computeOnPlane(
            const size_t* baseFaceIndexesIt,
            const size_t nFaces,
            const double lambda,
            const double penalty,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const double tetrahedronsDeterminants[],
            const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            void* memoryBuffer,
            double baseBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void computeOnPlane(
            const size_t* baseFaceIndexesIt,
            const size_t nFaces,
            const double lambda,
            const double penalty,
            const double conditionValue,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const double tetrahedronsDeterminants[],
            const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            void* memoryBuffer,
            double baseBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void compute(
            const size_t* baseFaceIndexesIt,
            const size_t* neigbourFaceIndexesIt,
            const size_t nFaces,
            const double lambda,
            const double penalty,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const double tetrahedronsDeterminants[],
            const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            void* memoryBuffer,
            double baseBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS],
            double neigbourBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double neigbourLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void compute(
            const size_t* baseFaceIndexesIt,
            const size_t* neigbourFaceIndexesIt,
            const size_t nFaces,
            const double lambda,
            const double penalty,
            const double conditionValue,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const double tetrahedronsDeterminants[],
            const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            void* memoryBuffer,
            double baseBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS],
            double neigbourBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double neigbourLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void compute(
            const size_t* baseFaceIndexesIt,
            const size_t nFaces,
            const double lambda,
            const double penalty,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const double tetrahedronsDeterminants[],
            const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            void* memoryBuffer,
            double baseBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);

        void compute(
            const size_t* baseFaceIndexesIt,
            const size_t nFaces,
            const double lambda,
            const double penalty,
            const double conditionValue,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const double tetrahedronsDeterminants[],
            const double transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            void* memoryBuffer,
            double baseBilinearTetrahedronsAdjusments[][FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS],
            double baseLinearTetrahedronsAdjusments[][Basis::N_FUNCTIONS]);
    }
}
