#pragma once
#include "Coordinates.h"
#include "GeometryConstants.h"
#include "LocalCoordinates3D.h"
#include "LinearLagrangeBasis.h"
#include "FaceLAC.h"
#include "ElementLAC.h"

namespace DG
{
    using Basis = LinearLagrangeBasis;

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
                              double bilinearTetrahedronsAdjusmentsSide2[][ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS]);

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
                                      double bilinearTetrahedronsAdjusmentsSide2[][ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS]);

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
                                           double bilinearTetrahedronsAdjusmentsSide2[][ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS]);
};

