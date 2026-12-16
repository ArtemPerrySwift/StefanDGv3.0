#ifndef NO_REPEAT
#include "Solution.h"
#include "StefanTask.h"
#include "gmsh.h"
#include "SLAE.h"
#include "FaceLAC.h"
#include "ElementLAC.h"
#include "ElementCalculator.h"
#include "InteriorCalculator.h"
#include "DirichletCalculator.h"
#include "NewmanCalculator.h"
#include "CoordinatesFunctions.h"
#include "NodesFunctions.h"
#include <iostream>
#endif

//#define INITIAL

namespace DG
{
#ifndef NO_REPEAT
        const uint8_t ELEMENTS_TAGS_BUFFER_MAX_SIZE = 10;
#endif
#ifdef INITIAL
        double* computeInitialDOFsForStefanTask(const unsigned int nRegions,
                                                const MaterialPhase* const regionsMaterialPhases[],
                                                size_t* regionsStartTetrahedronsIndexes)
        {
            gmsh::model::mesh::getRegionsTetrahedronsStartIndexes(regionsStartTetrahedronsIndexes);
            size_t nNodes = gmsh::model::mesh::getNodesCount();

            size_t nTetNodes = 4 * regionsStartTetrahedronsIndexes[nRegions];
            double* DOFs = (double*)malloc(nTetNodes * sizeof(double));

            void* memoryBufffer = malloc(nTetNodes * sizeof(size_t) + (nNodes + 1) * sizeof(Coordinates));
            size_t* tetNodesTags = (size_t*)memoryBufffer;
            gmsh::model::mesh::getTetrahedrons(tetNodesTags);

            Coordinates* nodes = (Coordinates*)(tetNodesTags + nTetNodes);
            gmsh::model::mesh::getNodes((double(*)[3])nodes);

            size_t* tetNodesTagIt = tetNodesTags;
            double* DOFIt = DOFs;
            size_t iTet = *regionsStartTetrahedronsIndexes * constants::tetrahedron::N_NODES;
            size_t regionEndTetNodeIndex;
            for (unsigned int i = 0; i < nRegions; ++i)
            {
                ++regionsStartTetrahedronsIndexes;
                regionEndTetNodeIndex = *regionsStartTetrahedronsIndexes * constants::tetrahedron::N_NODES;
                if ((*regionsMaterialPhases)->state == MaterialPhase::SOLID)
                {
                    for (; iTet < regionEndTetNodeIndex; ++iTet)
                    {
                        *DOFIt = StefanTask::initialCondition<MaterialPhase::SOLID>(nodes[*tetNodesTagIt]);
                        ++DOFIt;
                        ++tetNodesTagIt;
                    }

                }
                else
                {
                    for (; iTet < regionEndTetNodeIndex; ++iTet)
                    {
                        *DOFIt = StefanTask::initialCondition<MaterialPhase::LIQUID>(nodes[*tetNodesTagIt]);
                        ++DOFIt;
                        ++tetNodesTagIt;
                    }
                }
                ++regionsMaterialPhases;
            }

            free(memoryBufffer);
            return DOFs;
        }
#endif
        static void processRegions(const unsigned int nRegions,
            const MaterialPhase* const* regionMaterialPhaseIt,
            const double dt,
            const double penalty,
#ifndef INITIAL
            const char* currentModelName,
            const char* previousModelName,
            const Solution& previousSolution,
#endif
            void* calculationBuffer,
            const size_t* regionStartTetrahedronIndexIt,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const size_t* regionInteriorFacesStartIndexIt,
            const size_t* baseFacesIndexes,
            const size_t* neighborFacesIndexes,
            double   determinants[],
            double   transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            double*  bilinearAdjusmentsIt,
            double** regionsBilinearAdjasmentsIt,
            double*  crossBilinearAdjusmentsIt,
            double*  initialIt,
            double*  fIt,
            double** regionsLinearAdjusments)
        {
#ifndef INITIAL
            gmsh::model::setCurrent(previousModelName);
#endif
            for (unsigned int i = 0; i < nRegions; ++i)
            {
                size_t nRegionTetrahedrons = *(regionStartTetrahedronIndexIt + 1) - *regionStartTetrahedronIndexIt;
#ifdef INITIAL
                if ((*regionMaterialPhaseIt)->state == MaterialPhase::LIQUID)
                {
                    ElementsAdjusments::compute<MaterialPhase::LIQUID>(nodes,
                        tetrahedronsNodesTags + *regionStartTetrahedronIndexIt,
                        nRegionTetrahedrons,
                        (*regionMaterialPhaseIt)->thermalConductivity,
                        (*regionMaterialPhaseIt)->density * (*regionMaterialPhaseIt)->heatCapacity / dt,
                        calculationBuffer,
                        determinants + *regionStartTetrahedronIndexIt,
                        transpLocalJacobianMatrix + *regionStartTetrahedronIndexIt,
                        (double(*)[Basis::N_FUNCTIONS])initialIt,
                        (double(*)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])bilinearAdjusmentsIt,
                        (double(*)[Basis::N_FUNCTIONS])fIt);
                }
                else
                {
                    ElementsAdjusments::compute<MaterialPhase::SOLID>(nodes,
                        tetrahedronsNodesTags + *regionStartTetrahedronIndexIt,
                        nRegionTetrahedrons,
                        (*regionMaterialPhaseIt)->thermalConductivity,
                        (*regionMaterialPhaseIt)->density * (*regionMaterialPhaseIt)->heatCapacity / dt,
                        calculationBuffer,
                        determinants + *regionStartTetrahedronIndexIt,
                        transpLocalJacobianMatrix + *regionStartTetrahedronIndexIt,
                        (double(*)[Basis::N_FUNCTIONS])initialIt,
                        (double(*)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])bilinearAdjusmentsIt,
                        (double(*)[Basis::N_FUNCTIONS])fIt);
                }
#else
                ElementsAdjusments::compute(nodes,
                    tetrahedronsNodesTags + *regionStartTetrahedronIndexIt,
                    nRegionTetrahedrons,
                    (*regionMaterialPhaseIt)->thermalConductivity,
                    (*regionMaterialPhaseIt)->density * (*regionMaterialPhaseIt)->heatCapacity / dt,
                    previousSolution,
                    calculationBuffer,
                    determinants + *regionStartTetrahedronIndexIt,
                    transpLocalJacobianMatrix + *regionStartTetrahedronIndexIt,
                    (double(*)[Basis::N_FUNCTIONS])initialIt,
                    (double(*)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])bilinearAdjusmentsIt,
                    (double(*)[Basis::N_FUNCTIONS])fIt);
#endif

                * regionsBilinearAdjasmentsIt = bilinearAdjusmentsIt - (*regionStartTetrahedronIndexIt) * ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;
                *regionsLinearAdjusments = fIt - (*regionStartTetrahedronIndexIt) * Basis::N_FUNCTIONS;

                size_t nInteriorFaces = *(regionInteriorFacesStartIndexIt + 1) - *regionInteriorFacesStartIndexIt;
                processInteriorFaces(baseFacesIndexes + *regionInteriorFacesStartIndexIt,
                    neighborFacesIndexes + *regionInteriorFacesStartIndexIt,
                    nInteriorFaces,
                    (*regionMaterialPhaseIt)->thermalConductivity,
                    penalty,
                    nodes,
                    tetrahedronsNodesTags,
                    determinants,
                    transpLocalJacobianMatrix,
                    calculationBuffer,
                    (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])crossBilinearAdjusmentsIt,
                    (double(*)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])bilinearAdjusmentsIt - *regionStartTetrahedronIndexIt,
                    (double(*)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])bilinearAdjusmentsIt - *regionStartTetrahedronIndexIt);

                ++regionInteriorFacesStartIndexIt;

                initialIt += nRegionTetrahedrons * Basis::N_FUNCTIONS;
                fIt += nRegionTetrahedrons * Basis::N_FUNCTIONS;
                bilinearAdjusmentsIt += nRegionTetrahedrons * ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

                crossBilinearAdjusmentsIt += nInteriorFaces * FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

                ++regionStartTetrahedronIndexIt;
                ++regionMaterialPhaseIt;
                ++regionsBilinearAdjasmentsIt;
                ++regionsLinearAdjusments;
            }
#ifndef INITIAL
            gmsh::model::setCurrent(currentModelName);
#endif
        }

#ifndef NO_REPEAT
        void initSolver()
        {
            ElementLAC<Basis>::init();
            FaceLAC<Basis>::init();
        }

        void finalizeSolver()
        {
            ElementLAC<Basis>::finalize();
            FaceLAC<Basis>::finalize();
        }

        static void proceedBoundaries(const Boundary* boundaryIt,
            const unsigned int nBoundaries,
            const size_t baseFaceIndexes[],
            const size_t neigbourFaceIndexes[],
            size_t* surfaceFacesStartIndexeIt,
            const MaterialPhase* const regionMaterialPhases[],
            const double penalty,
            void* calculationBuffer,
            const size_t* regionStartTetrahedronIndexIt,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
            const double tetrahedronsDeterminnats[],
            const double  transpLocalJacobianMatrix[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
            double* const regionsBilinearAdjusments[],
            double* const regionsLinearAdjusmenst[])
        {

            for (unsigned int i = 0; i < nBoundaries; ++i)
            {
                if (boundaryIt->condition == nullptr)
                {
                    continue;
                }
                const size_t nFaces = *(surfaceFacesStartIndexeIt + 1) - *surfaceFacesStartIndexeIt;
                const size_t* boundaryBasesFacesIndexes = baseFaceIndexes + *surfaceFacesStartIndexeIt;
                if (boundaryIt->regionsIndexes[1] == UINT_MAX)
                {

                    switch (boundaryIt->condition->macroType)
                    {
                    case  Boundary::Condition::MacroType::STEFAN_V:
                    case  Boundary::Condition::MacroType::DIRICHLET_V:
                    {
                        if (boundaryIt->type == Boundary::PLANE_SURFACE)
                        {
                            DirichletAdjusments::computeOnPlane(boundaryBasesFacesIndexes,
                                nFaces,
                                regionMaterialPhases[boundaryIt->regionsIndexes[0]]->thermalConductivity,
                                penalty,
                                ((Boundary::ValueCondition*)(boundaryIt->condition))->value,
                                nodes,
                                tetrahedronsNodesTags,
                                tetrahedronsDeterminnats,
                                transpLocalJacobianMatrix,
                                calculationBuffer,
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[0]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]]);
                        }
                        else
                        {
                            DirichletAdjusments::compute(boundaryBasesFacesIndexes,
                                nFaces,
                                regionMaterialPhases[boundaryIt->regionsIndexes[0]]->thermalConductivity,
                                penalty,
                                ((Boundary::ValueCondition*)(boundaryIt->condition))->value,
                                nodes,
                                tetrahedronsNodesTags,
                                tetrahedronsDeterminnats,
                                transpLocalJacobianMatrix,
                                calculationBuffer,
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[0]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]]);
                        }
                        break;
                    }
                    case  Boundary::Condition::MacroType::DIRICHLET_F:
                    {
                        if (boundaryIt->type == Boundary::PLANE_SURFACE)
                        {
                            DirichletAdjusments::computeOnPlane(boundaryBasesFacesIndexes,
                                nFaces,
                                regionMaterialPhases[boundaryIt->regionsIndexes[0]]->thermalConductivity,
                                penalty,
                                nodes,
                                tetrahedronsNodesTags,
                                tetrahedronsDeterminnats,
                                transpLocalJacobianMatrix,
                                calculationBuffer,
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[0]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]]);
                        }
                        else
                        {
                            DirichletAdjusments::compute(boundaryBasesFacesIndexes,
                                nFaces,
                                regionMaterialPhases[boundaryIt->regionsIndexes[0]]->thermalConductivity,
                                penalty,
                                nodes,
                                tetrahedronsNodesTags,
                                tetrahedronsDeterminnats,
                                transpLocalJacobianMatrix,
                                calculationBuffer,
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[0]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]]);
                        }
                        break;
                    }
                    case  Boundary::Condition::MacroType::NEWMAN_V:
                    {
                        NewmanAdjusments::compute(boundaryBasesFacesIndexes,
                            nFaces,
                            ((Boundary::ValueCondition*)(boundaryIt->condition))->value,
                            nodes,
                            tetrahedronsNodesTags,
                            (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]]);

                        break;
                    }
                    case  Boundary::Condition::MacroType::NEWMAN_F:
                    {
                        NewmanAdjusments::compute(boundaryBasesFacesIndexes,
                            nFaces,
                            nodes,
                            tetrahedronsNodesTags,
                            calculationBuffer,
                            (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]]);

                        break;
                    }
                    default:
                    {
                        break;
                    }
                    }
                }
                else
                {
                    const size_t* boundaryNeighbourFacesIndexes = neigbourFaceIndexes + *surfaceFacesStartIndexeIt;
                    switch (boundaryIt->condition->macroType)
                    {
                    case  Boundary::Condition::MacroType::STEFAN_V:
                    case  Boundary::Condition::MacroType::DIRICHLET_V:
                    {
                        if (boundaryIt->type == Boundary::PLANE_SURFACE)
                        {
                            DirichletAdjusments::computeOnPlane(boundaryBasesFacesIndexes,
                                boundaryNeighbourFacesIndexes,
                                nFaces,
                                regionMaterialPhases[boundaryIt->regionsIndexes[0]]->thermalConductivity,
                                penalty,
                                ((Boundary::ValueCondition*)(boundaryIt->condition))->value,
                                nodes,
                                tetrahedronsNodesTags,
                                tetrahedronsDeterminnats,
                                transpLocalJacobianMatrix,
                                calculationBuffer,
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[0]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]],
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[1]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[1]]);
                        }
                        else
                        {
                            DirichletAdjusments::compute(boundaryBasesFacesIndexes,
                                boundaryNeighbourFacesIndexes,
                                nFaces,
                                regionMaterialPhases[boundaryIt->regionsIndexes[0]]->thermalConductivity,
                                penalty,
                                ((Boundary::ValueCondition*)(boundaryIt->condition))->value,
                                nodes,
                                tetrahedronsNodesTags,
                                tetrahedronsDeterminnats,
                                transpLocalJacobianMatrix,
                                calculationBuffer,
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[0]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]],
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[1]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[1]]);
                        }
                        break;
                    }
                    case  Boundary::Condition::MacroType::DIRICHLET_F:
                    {
                        if (boundaryIt->type == Boundary::PLANE_SURFACE)
                        {
                            DirichletAdjusments::computeOnPlane(boundaryBasesFacesIndexes,
                                boundaryNeighbourFacesIndexes,
                                nFaces,
                                regionMaterialPhases[boundaryIt->regionsIndexes[0]]->thermalConductivity,
                                penalty,
                                nodes,
                                tetrahedronsNodesTags,
                                tetrahedronsDeterminnats,
                                transpLocalJacobianMatrix,
                                calculationBuffer,
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[0]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]],
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[1]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[1]]);
                        }
                        else
                        {
                            DirichletAdjusments::compute(boundaryBasesFacesIndexes,
                                boundaryNeighbourFacesIndexes,
                                nFaces,
                                regionMaterialPhases[boundaryIt->regionsIndexes[0]]->thermalConductivity,
                                penalty,
                                nodes,
                                tetrahedronsNodesTags,
                                tetrahedronsDeterminnats,
                                transpLocalJacobianMatrix,
                                calculationBuffer,
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[0]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]],
                                (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[boundaryIt->regionsIndexes[1]],
                                (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[1]]);
                        }
                        break;
                    }
                    case  Boundary::Condition::MacroType::NEWMAN_V:
                    {
                        NewmanAdjusments::compute(boundaryBasesFacesIndexes,
                            boundaryNeighbourFacesIndexes,
                            nFaces,
                            ((Boundary::ValueCondition*)(boundaryIt->condition))->value,
                            nodes,
                            tetrahedronsNodesTags,
                            (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]],
                            (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[1]]);
                        break;
                    }
                    case  Boundary::Condition::MacroType::NEWMAN_F:
                    {
                        NewmanAdjusments::compute(boundaryBasesFacesIndexes,
                            boundaryNeighbourFacesIndexes,
                            nFaces,
                            nodes,
                            tetrahedronsNodesTags,
                            calculationBuffer,
                            (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[0]],
                            (double(*)[Basis::N_FUNCTIONS])regionsLinearAdjusmenst[boundaryIt->regionsIndexes[1]]);
                        break;
                    }

                    case  Boundary::Condition::MacroType::CONFORM_INTERFACE:
                    {
                        printf("Conform interafce condition is not implemented yet");
                        break;
                    }
                    default:
                    {
                        break;
                    }
                    }
                }

                ++boundaryIt;
                ++surfaceFacesStartIndexeIt;
            }
        }

        static size_t proceedNoncofromInterfaces(const NonconformInterface nonconformInterfaces[],
                                                 const unsigned int nNonconformInterfaces,
                                                 const size_t baseFaceIndexes[],
                                                 const size_t neigbourFaceIndexes[],
                                                 size_t surfaceFacesStartIndexes[],
                                                 const double penalty,
                                                 void* calculationBuffer,
                                                 const size_t* regionStartTetrahedronIndexIt,
                                                 const Coordinates nodes[],
                                                 const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES],
                                                 const double tetrahedronsDeterminnats[],
                                                 const double  transpLocalJacobianMatrixes[][LocalCoordinates3D::COUNT * Coordinates::COUNT],
                                                 double* const regionsBilinearAdjusments[],
                                                 unsigned int** interfaceFragmentsTrianglesIndexesIt,
                                                 unsigned int* interfacFragmentsCountIt,
                                                 double** crossAdjusmentsIt)
        {
            size_t nAllFragments = 0;
            for (unsigned int i = 0; i < nNonconformInterfaces; ++i)
            {
                const size_t* boundaryBasesFacesIndexes = baseFaceIndexes + surfaceFacesStartIndexes[nonconformInterfaces->sideIndexes[0]];
                const size_t* boundaryNeigbourFacesIndexes = baseFaceIndexes + surfaceFacesStartIndexes[nonconformInterfaces->sideIndexes[1]];

                unsigned int nFragments;
                gmsh::model::surfaces::createFragmentModel(nonconformInterfaces->sidesTags, "FragmentModel", interfaceFragmentsTrianglesIndexesIt, &nFragments);
                nAllFragments += nFragments;
                *interfacFragmentsCountIt = nFragments;

                gmsh::model::mesh::generate(constants::DIMENSION_2D);
                size_t nNodes = gmsh::model::mesh::getNodesCount();
                Coordinates* fragmentsModelsNodes = (Coordinates*)malloc((nNodes + 1) * sizeof(Coordinates));
                gmsh::model::mesh::getNodes((double(*)[3])fragmentsModelsNodes);
                size_t* trianglesStartIndexes = (size_t*)malloc((nFragments + 1) * sizeof(size_t));
                gmsh::model::mesh::getSurfacesTrianglesStartIndexes(trianglesStartIndexes);
                size_t* triangleNodesTagsIt = (size_t*)malloc(trianglesStartIndexes[nFragments] * constants::triangle::N_NODES * sizeof(size_t));
                gmsh::model::mesh::getTriangles(triangleNodesTagsIt);

                *crossAdjusmentsIt = (double*)malloc(nFragments * FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS * sizeof(double));
                processFacesOnNonconformInterface(boundaryBasesFacesIndexes,
                    boundaryNeigbourFacesIndexes,
                    *interfaceFragmentsTrianglesIndexesIt,
                    *interfaceFragmentsTrianglesIndexesIt + nFragments,
                    nFragments,
                    trianglesStartIndexes,
                    fragmentsModelsNodes,
                    (const size_t(*)[constants::triangle::N_NODES])triangleNodesTagsIt,
                    nodes,
                    tetrahedronsNodesTags,
                    tetrahedronsDeterminnats, 
                    transpLocalJacobianMatrixes,
                    nonconformInterfaces->thermalConductivity,
                    penalty,
                    calculationBuffer,
                    (double(*)[FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS]) * crossAdjusmentsIt,
                    (double(*)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[nonconformInterfaces->regionsIndexes[0]],
                    (double(*)[ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS])regionsBilinearAdjusments[nonconformInterfaces->regionsIndexes[1]]);

                gmsh::model::remove();
                free(fragmentsModelsNodes);
                free(trianglesStartIndexes);
                free(triangleNodesTagsIt);

                ++interfaceFragmentsTrianglesIndexesIt;
                ++crossAdjusmentsIt;
                ++interfacFragmentsCountIt;
            }

            return nAllFragments;
        }

        static size_t findFirstStartTetrahedronTag(size_t* regionStartTetrahedronsTagIt)
        {
            while (*regionStartTetrahedronsTagIt == 0);
            return *regionStartTetrahedronsTagIt;
        }

        template<MaterialPhase::State state>
        static double computeErrors(const LocalCoordinates3D* localPointIt,
            const double jacobian[LocalCoordinates3D::COUNT * Coordinates::COUNT],
            const Coordinates tetrahedronStartPoint,
            const double* tetrahedronDOFs,
            const double t,
            double* errorIt,
            double* analitical)
        {
            Coordinates point;
            double err, analSolution;
            for (uint8_t i = 0; i < NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps; ++i)
            {
                CoordinatesFunctions::translate(*localPointIt, tetrahedronStartPoint, jacobian, point);
                analSolution = StefanTask::analyticalSolution<state>(point, t);
                err = (analSolution - LinearLagrangeBasis::compute(*localPointIt, tetrahedronDOFs));
                *analitical = analSolution * analSolution;
                *errorIt = err * err;
                ++errorIt;
                ++localPointIt;
                ++analitical;
            }
            return 0.0;
        }

        static double computeEnergyError(const double (*DOFs)[Basis::N_FUNCTIONS],
            const unsigned int nRegions,
            const MaterialPhase* const* regionMaterialPhaseIt,
            const size_t* regionStartTetrahedronIndexIt,
            Coordinates nodes[],
            const size_t(*tetrahedronNodesIndexesIt)[constants::tetrahedron::N_NODES],
            double t)
        {
            double jacobianMatrix[LocalCoordinates3D::COUNT * Coordinates::COUNT];
            double errors[NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps];
            double analiticals[NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::nSteps];
            //double detSum = 0.0;
            double error = 0.0;
            double analitical = 0.0;

            size_t j = *regionStartTetrahedronIndexIt;
            for (unsigned int i = 0; i < nRegions; ++i)
            {
                ++regionStartTetrahedronIndexIt;
                size_t iRegionTetrahedronsEnd = *regionStartTetrahedronIndexIt;

                if ((*regionMaterialPhaseIt)->state == MaterialPhase::SOLID)
                {
                    for (; j < iRegionTetrahedronsEnd; ++j)
                    {
                        double det = CoordinatesFunctions::computeJacobianMatrix(nodes, *tetrahedronNodesIndexesIt, jacobianMatrix);
                        computeErrors<MaterialPhase::SOLID>(NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::localPoints, jacobianMatrix, nodes[**tetrahedronNodesIndexesIt], *DOFs, t, errors, analiticals);
                        error += det * NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::integrate(errors);
                        analitical += det * NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::integrate(analiticals);
                        //detSum += det;

                        ++tetrahedronNodesIndexesIt;
                        ++DOFs;
                    }
                }
                else
                {
                    for (; j < iRegionTetrahedronsEnd; ++j)
                    {
                        double det = CoordinatesFunctions::computeJacobianMatrix(nodes, *tetrahedronNodesIndexesIt, jacobianMatrix);
                        computeErrors<MaterialPhase::LIQUID>(NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::localPoints, jacobianMatrix, nodes[**tetrahedronNodesIndexesIt], *DOFs, t, errors, analiticals);
                        error += det * NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::integrate(errors);
                        analitical += det * NumericalIntegration::Tetrahedron::Gauss<Basis::ORDER + 1>::integrate(analiticals);
                        //detSum += det;

                        ++tetrahedronNodesIndexesIt;
                        ++DOFs;
                    }
                }
                ++regionMaterialPhaseIt;
            }


            //return sqrt(error) / detSum * 6.0;
            return sqrt(error) / sqrt(analitical);
        }

        static void calculateDirichletError(const double* computedValueIt,
                                            const uint8_t nValues,
                                            const double dirichletValue,
                                            double* errorIt)
        {
            for (uint8_t i = 0; i < nValues; ++i)
            {
                //*errorIt = abs(*computedValueIt - dirichletValue) / dirichletValue;
                *errorIt = abs(*computedValueIt - dirichletValue);
                ++errorIt;
                ++computedValueIt;
            }
        }

        static void calculateDirichletError(const double* computedValueBaseSideIt,
            const double* computedValueNeighbourSideIt,
            const uint8_t nValues,
            const double dirichletValue,
            double* errorIt)
        {
            for (uint8_t i = 0; i < nValues; ++i)
            {
                //*errorIt = abs((*computedValueBaseSideIt + *computedValueNeighbourSideIt) / 2.0 - dirichletValue) / dirichletValue;
                *errorIt = abs((*computedValueBaseSideIt + *computedValueNeighbourSideIt) / 2.0 - dirichletValue);
                ++errorIt;
                ++computedValueBaseSideIt;
                ++computedValueNeighbourSideIt;
            }
        }

        static void calculateDirichletError(const double* computedValueIt,
            const uint8_t nValues,
            const double* dirichletValueIt,
            double* errorIt)
        {
            for (uint8_t i = 0; i < nValues; ++i)
            {
                //*errorIt = abs(*computedValueIt - *dirichletValueIt) / *dirichletValueIt;
                *errorIt = abs(*computedValueIt - *dirichletValueIt);
                ++errorIt;
                ++computedValueIt;
                ++dirichletValueIt;
            }
        }

        static void calculateDirichletError(const double* computedValueBaseSideIt,
            const double* computedValueNeighbourSideIt,
            const uint8_t nValues,
            const double* dirichletValueIt,
            double* errorIt)
        {
            for (uint8_t i = 0; i < nValues; ++i)
            {
                //*errorIt = abs((*computedValueBaseSideIt + *computedValueNeighbourSideIt) / 2.0 - *dirichletValueIt) / *dirichletValueIt;
                *errorIt = abs((*computedValueBaseSideIt + *computedValueNeighbourSideIt) / 2.0 - *dirichletValueIt);
                ++errorIt;
                ++computedValueBaseSideIt;
                ++computedValueNeighbourSideIt;
                ++dirichletValueIt;
            }
        }

        static double computeDirichletEnergyError(const Solution solution,
            const Boundary* boundaryIt,
            const unsigned int nBoundaries,
            const size_t baseFaceIndexes[],
            const size_t neigbourFaceIndexes[],
            const size_t* surfaceFacesStartIndexeIt,
            const MaterialPhase* const regionMaterialPhases[],
            const double penalty,
            void* calculationBuffer,
            const size_t* regionStartTetrahedronIndexIt,
            const Coordinates nodes[],
            const size_t tetrahedronsNodesTags[][constants::tetrahedron::N_NODES])
        {
            double energySum = 0.0;
            double conditionSum = 0.0;
            const LocalCoordinates2D* integrationPoints = NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::localPoints;
            size_t faceNodesTags[constants::triangle::N_NODES];
            double* errors = (double*)calculationBuffer;
            for (unsigned int i = 0; i < nBoundaries; ++i)
            {
                if (boundaryIt->condition == nullptr)
                {
                    continue;
                }
                const size_t nFaces = *(surfaceFacesStartIndexeIt + 1) - *surfaceFacesStartIndexeIt;
                const size_t* boundaryBasesFacesIndexes = baseFaceIndexes + *surfaceFacesStartIndexeIt;
                if (boundaryIt->regionsIndexes[1] == UINT_MAX)
                {
                    switch (boundaryIt->condition->macroType)
                    {
                    case  Boundary::Condition::MacroType::STEFAN_V:
                    case  Boundary::Condition::MacroType::DIRICHLET_V:
                    {
                        Coordinates normal;
                        double localEnergySum = 0.0;
                        double localDetSum = 0.0;
                        double* computedValues = errors;
                        for (size_t j = 0; j < nFaces; ++j)
                        {
                            size_t tetrahedronIndex = *(boundaryBasesFacesIndexes) / 4;
                            uint8_t localIndex = *(boundaryBasesFacesIndexes) % 4;

                            NodesFunctions::extractFaceNodesTags(localIndex, tetrahedronsNodesTags[tetrahedronIndex], faceNodesTags);
                            CoordinatesFunctions::computeNormal(nodes, faceNodesTags, normal);
                            double det = sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
                            localDetSum += det;

                            solution.computeByElementIndex(tetrahedronIndex, localIndex, integrationPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, computedValues);

                            calculateDirichletError(computedValues,
                                                    NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps,
                                                    ((Boundary::ValueCondition*)(boundaryIt->condition))->value,
                                                    errors);

                            localEnergySum += det * NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::integrate(errors);
                            ++boundaryBasesFacesIndexes;
                        }

                        conditionSum += localDetSum * ((Boundary::ValueCondition*)(boundaryIt->condition))->value;
                        energySum += localEnergySum;
                        break;
                    }

                    case  Boundary::Condition::MacroType::DIRICHLET_F:
                    {
                        double transpJacobian[LocalCoordinates2D::COUNT * Coordinates::COUNT];
                        Coordinates normal;
                        double localDetSum = 0.0;
                        double localEnergySum = 0.0;
                        double localDirichletEnerguSum = 0.0;
                        double* computedValues = errors;
                        double* dirichletValues = computedValues + NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps;

                        for (size_t j = 0; j < nFaces; ++j)
                        {
                            size_t tetrahedronIndex = *(boundaryBasesFacesIndexes) / 4;
                            uint8_t localIndex = *(boundaryBasesFacesIndexes) % 4;

                            NodesFunctions::extractFaceNodesTags(localIndex, tetrahedronsNodesTags[tetrahedronIndex], faceNodesTags);
                            CoordinatesFunctions::computeTranspJacobianToFace(nodes, faceNodesTags, transpJacobian);
                            Boundary::FunctionCondition::compute<Boundary::FunctionCondition::Type::DIRICHLET, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps>(
                                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::localPoints,
                                transpJacobian,
                                nodes[*faceNodesTags],
                                dirichletValues);
                            CoordinatesFunctions::computeNormal(transpJacobian, normal);

                            double det = sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
                            //localDetSum += det;

                            solution.computeByElementIndex(tetrahedronIndex, localIndex, integrationPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, computedValues);

                            calculateDirichletError(computedValues,
                                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps,
                                dirichletValues,
                                errors);

                            localDirichletEnerguSum += det * NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::integrate(dirichletValues);
                            localEnergySum += det * NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::integrate(errors);
                            ++boundaryBasesFacesIndexes;
                        }

                        conditionSum += localDirichletEnerguSum;
                        energySum += localEnergySum;
                        break;
                    }
                   
                    }
                }
                else
                {
                    const size_t* boundaryNeighbourFacesIndexes = neigbourFaceIndexes + *surfaceFacesStartIndexeIt;
                    switch (boundaryIt->condition->macroType)
                    {
                    case  Boundary::Condition::MacroType::STEFAN_V:
                    case  Boundary::Condition::MacroType::DIRICHLET_V:
                    {
                        Coordinates normal;
                        double localDetSum = 0.0;
                        double localEnergySum = 0.0;
                        double* baseSideComputedValues = errors;
                        double* neigbourSideComputedValues = baseSideComputedValues + NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps;

                        for (size_t j = 0; j < nFaces; ++j)
                        {
                            size_t tetrahedronIndex = *(boundaryBasesFacesIndexes) / 4;
                            uint8_t localIndex = *(boundaryBasesFacesIndexes) % 4;

                            NodesFunctions::extractFaceNodesTags(localIndex, tetrahedronsNodesTags[tetrahedronIndex], faceNodesTags);
                            CoordinatesFunctions::computeNormal(nodes, faceNodesTags, normal);
                            double det = sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
                            localDetSum += det;

                            solution.computeByElementIndex(tetrahedronIndex,
                                                           localIndex,
                                                           integrationPoints,
                                                           NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps,
                                                           baseSideComputedValues);
                            
                            tetrahedronIndex = *(boundaryNeighbourFacesIndexes) / 4;
                            localIndex = *(boundaryNeighbourFacesIndexes) % 4;

                            solution.computeByElementIndex(tetrahedronIndex, localIndex, integrationPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, neigbourSideComputedValues);

                            calculateDirichletError(baseSideComputedValues,
                                                    neigbourSideComputedValues,
                                                    NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps,
                                                    ((Boundary::ValueCondition*)(boundaryIt->condition))->value,
                                                    errors);

                            localEnergySum += det * NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::integrate(errors);

                            ++boundaryBasesFacesIndexes;
                            ++boundaryNeighbourFacesIndexes;
                        }

                        conditionSum += localDetSum * ((Boundary::ValueCondition*)(boundaryIt->condition))->value;
                        energySum += localEnergySum;
                        break;
                    }
                    case  Boundary::Condition::MacroType::DIRICHLET_F:
                    {
                        double transpJacobian[LocalCoordinates2D::COUNT * Coordinates::COUNT];

                        Coordinates normal;
                        double localDirichletEnerguSum = 0.0;
                        double localEnergySum = 0.0;
                        double* baseSideComputedValues = errors;
                        double* neigbourSideComputedValues = baseSideComputedValues + NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps;
                        double* dirichletValues = neigbourSideComputedValues + NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps;

                        for (size_t j = 0; j < nFaces; ++j)
                        {
                            size_t tetrahedronIndex = *(boundaryBasesFacesIndexes) / 4;
                            uint8_t localIndex = *(boundaryBasesFacesIndexes) % 4;

                            NodesFunctions::extractFaceNodesTags(localIndex, tetrahedronsNodesTags[tetrahedronIndex], faceNodesTags);
                            CoordinatesFunctions::computeTranspJacobianToFace(nodes, faceNodesTags, transpJacobian);
                            Boundary::FunctionCondition::compute<Boundary::FunctionCondition::Type::DIRICHLET, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps>(
                                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::localPoints,
                                transpJacobian,
                                nodes[*faceNodesTags],
                                dirichletValues);
                            CoordinatesFunctions::computeNormal(transpJacobian, normal);
                            double det = sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
                            //localDetSum += det;

                            solution.computeByElementIndex(tetrahedronIndex,
                                localIndex,
                                integrationPoints,
                                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps,
                                baseSideComputedValues);

                            tetrahedronIndex = *(boundaryNeighbourFacesIndexes) / 4;
                            localIndex = *(boundaryNeighbourFacesIndexes) % 4;

                            solution.computeByElementIndex(tetrahedronIndex, localIndex, integrationPoints, NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps, neigbourSideComputedValues);

                            calculateDirichletError(baseSideComputedValues,
                                neigbourSideComputedValues,
                                NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::nSteps,
                                dirichletValues,
                                errors);

                            localEnergySum += det * NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::integrate(errors);
                            localDirichletEnerguSum += det * NumericalIntegration::Triangle::Gauss<Basis::ORDER + 1>::integrate(dirichletValues);
                            ++boundaryBasesFacesIndexes;
                            ++boundaryNeighbourFacesIndexes;
                        }

                        conditionSum += localDirichletEnerguSum;
                        energySum += localEnergySum;
                        break;
                    }
                    default:
                    {
                        break;
                    }
                    }
                }

                ++boundaryIt;
                ++surfaceFacesStartIndexeIt;
            }

            //return 2.0 * energySum / detSum;
            return energySum / conditionSum;
        }
#endif

#ifdef INITIAL
        double solveInitialStefanTask(
#else
        double solveStefanTask(
#endif
            const unsigned int nRegions,
            const MaterialPhase* const regionsMaterialPhases[],
            const Boundary boundaries[],
            const unsigned int nBoundaries,
            const NonconformInterface nonconformInterfaces[],
            const unsigned int nNonconformInterfaces,
#ifndef INITIAL
            const double t,
#endif
            const double dt,
            const double penalty,
#ifndef INITIAL
            const char* currentSolutionModelName,
            const Solution& previousSolution,
            const char* previousSolutionModelName,
#endif
            void* calculationBuffer,
            void* additionalBuffer,
            Solution* solutionIt)
        {
            size_t* regionsStartTetrahedronsIndexes = (size_t*)additionalBuffer;
            size_t* surfacesFacesStartIndexes = regionsStartTetrahedronsIndexes + nRegions + 1;
            size_t* regionsStartTetrahedronsTags = surfacesFacesStartIndexes + nBoundaries + 1;
            size_t* regionsInteriorFacesStartIndexes = regionsStartTetrahedronsTags + nRegions + 1;

            double** regionsBilinearAdjusments = (double**)(regionsInteriorFacesStartIndexes + nRegions + 1);
            double** regionsLinearAdjusments = regionsBilinearAdjusments + nRegions;

            unsigned int** interfacesFragmentsTrianglesIndexes = (unsigned int**)(regionsLinearAdjusments + nRegions);
            unsigned int* interfacFragmentsCount = (unsigned int*)(interfacesFragmentsTrianglesIndexes + nNonconformInterfaces);
            double** nonconformCrossAdjusments = (double**)(interfacFragmentsCount + nNonconformInterfaces);

            size_t nNodes = gmsh::model::mesh::getNodesCount();
            Coordinates* nodes = (Coordinates*)malloc((nNodes + 1) * sizeof(Coordinates));
            gmsh::model::mesh::getNodes((double(*)[3])nodes);

            gmsh::model::mesh::getSurfacesTrianglesStartIndexes(surfacesFacesStartIndexes);
            gmsh::model::mesh::getRegionsTetrahedronsStartIndexes(regionsStartTetrahedronsIndexes);
            size_t nTetrahedrons = regionsStartTetrahedronsIndexes[nRegions];
            double* bilinearAdjusments = (double*)malloc(nTetrahedrons * ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS * sizeof(double));
            size_t nTetNodes = nTetrahedrons * constants::tetrahedron::N_NODES;
            size_t tetFecesBufferSize = nTetrahedrons * constants::tetrahedron::N_FACES + surfacesFacesStartIndexes[nBoundaries];
            size_t* tetFacesIndexes = (size_t*)malloc(tetFecesBufferSize * sizeof(size_t));
            size_t* tetBaseFacesIndexes = tetFacesIndexes;
            size_t* tetNeigbourFacesIndexes = tetFacesIndexes + tetFecesBufferSize / 2;
            size_t* tetNodesTag = (size_t*)malloc(nTetNodes * sizeof(size_t));

            gmsh::model::mesh::getTetrahedrons(regionsStartTetrahedronsTags, tetNodesTag, regionsInteriorFacesStartIndexes, tetBaseFacesIndexes, tetNeigbourFacesIndexes);

            size_t nInteriorFaces = regionsInteriorFacesStartIndexes[nRegions] - regionsInteriorFacesStartIndexes[0];

            size_t nBilinearAdjusments = nTetrahedrons * ElementLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS + nInteriorFaces * 2 * FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

            size_t nDOFs = nTetrahedrons * Basis::N_FUNCTIONS;

            Eigen::VectorXd initial(nDOFs);
            Eigen::VectorXd f(nDOFs);

            double* initialPtr = initial.data();
            double* fPtr = f.data();

            double* tetrahedronsDeterminants = (double*)malloc(nTetrahedrons * sizeof(double));
            double (*transpLocalJacobianMatrixies)[LocalCoordinates3D::COUNT * Coordinates::COUNT] =
                (double(*)[LocalCoordinates3D::COUNT * Coordinates::COUNT])malloc(nTetrahedrons * LocalCoordinates3D::COUNT * Coordinates::COUNT * sizeof(double));

            double* bilinearAdjusmentsIt = bilinearAdjusments;
            double* initialIt = initial.data();
            double* fIt = f.data();


            const MaterialPhase* const* materialPhasePtrIt = regionsMaterialPhases;
            const size_t* regionStartTetrahedronIndexIt = regionsStartTetrahedronsIndexes;
            double (*transpLocalJacobianMatrixIt)[LocalCoordinates3D::COUNT * Coordinates::COUNT] = transpLocalJacobianMatrixies;

            double* crossBilinearAdjusments = (double*)malloc(nInteriorFaces * FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS * sizeof(double));
#ifdef INITIAL
            processRegions(nRegions,
                regionsMaterialPhases,
                dt,
                penalty,
                calculationBuffer,
                regionStartTetrahedronIndexIt,
                nodes,
                (size_t(*)[constants::tetrahedron::N_NODES])tetNodesTag,
                regionsInteriorFacesStartIndexes,
                tetBaseFacesIndexes,
                tetNeigbourFacesIndexes,
                tetrahedronsDeterminants,
                transpLocalJacobianMatrixIt,
                bilinearAdjusmentsIt,
                regionsBilinearAdjusments,
                crossBilinearAdjusments,
                initialIt,
                fIt,
                regionsLinearAdjusments);
#else
            processRegions(nRegions,
                regionsMaterialPhases,
                dt,
                penalty,
                currentSolutionModelName,
                previousSolutionModelName,
                previousSolution,
                calculationBuffer,
                regionStartTetrahedronIndexIt,
                nodes,
                (size_t(*)[constants::tetrahedron::N_NODES])tetNodesTag,
                regionsInteriorFacesStartIndexes,
                tetBaseFacesIndexes,
                tetNeigbourFacesIndexes,
                tetrahedronsDeterminants,
                transpLocalJacobianMatrixIt,
                bilinearAdjusmentsIt,
                regionsBilinearAdjusments,
                crossBilinearAdjusments,
                initialIt,
                fIt,
                regionsLinearAdjusments);
#endif

            proceedBoundaries(boundaries,
                nBoundaries,
                tetBaseFacesIndexes,
                tetNeigbourFacesIndexes,
                surfacesFacesStartIndexes,
                regionsMaterialPhases,
                penalty,
                calculationBuffer,
                regionStartTetrahedronIndexIt,
                nodes,
                (size_t(*)[constants::tetrahedron::N_NODES])tetNodesTag,
                tetrahedronsDeterminants,
                transpLocalJacobianMatrixIt,
                regionsBilinearAdjusments,
                regionsLinearAdjusments);

            size_t nFragments = proceedNoncofromInterfaces(nonconformInterfaces,
                nNonconformInterfaces,
                tetBaseFacesIndexes,
                tetNeigbourFacesIndexes,
                surfacesFacesStartIndexes,
                penalty,
                calculationBuffer,
                regionStartTetrahedronIndexIt,
                nodes,
                (size_t(*)[constants::tetrahedron::N_NODES])tetNodesTag,
                tetrahedronsDeterminants,
                transpLocalJacobianMatrixIt,
                regionsBilinearAdjusments,
                interfacesFragmentsTrianglesIndexes,
                interfacFragmentsCount,
                nonconformCrossAdjusments);

            nBilinearAdjusments += nFragments * 2 * FaceLAC<Basis>::N_LOCAL_MATRIX_ELEMENTS;

            Eigen::Index* regionsDOFsStartIndexes = (Eigen::Index*)malloc(nRegions * sizeof(Eigen::Index));
            Eigen::Triplet<double, Eigen::Index>* triplets = (Eigen::Triplet<double, Eigen::Index>*)malloc(nBilinearAdjusments * sizeof(Eigen::Triplet<double, Eigen::Index>));

            SLAE::build(nRegions,
                bilinearAdjusments,
                crossBilinearAdjusments,
                regionStartTetrahedronIndexIt,
                regionsInteriorFacesStartIndexes,
                surfacesFacesStartIndexes,
                tetBaseFacesIndexes,
                tetNeigbourFacesIndexes,
                nonconformInterfaces,
                nNonconformInterfaces,
                interfacesFragmentsTrianglesIndexes,
                interfacFragmentsCount,
                nonconformCrossAdjusments,
                regionsDOFsStartIndexes,
                triplets);

            Eigen::SparseMatrix<double, 0, Eigen::Index> A(nDOFs, nDOFs);
            A.setFromTriplets(triplets, triplets + nBilinearAdjusments);
            free(triplets);
            printf("Building matrix finished\n");

            printf("\nSolving slae...\n");

//#define DEBUG_SHOW_SLAE true;
#if DEBUG_SHOW_SLAE
            std::cout << A << std::endl;
            std::cout << "Intitial" << std::endl;
            std::cout << initial << std::endl;
            std::cout << "Power vector" << std::endl;
            std::cout << f << std::endl;
#endif
            Eigen::LeastSquaresConjugateGradient<Eigen::SparseMatrix<double, 0, Eigen::Index>> solver;
            //Eigen::BiCGSTAB<Eigen::SparseMatrix<double, 0, Eigen::Index>> solver;
            solver.setMaxIterations(MAX_ITERATIONS);
            //Eigen::Index maxIter = solver.maxIterations();
            //double tol = solver.tolerance();
            solver.compute(A);
            solutionIt->_DOFs = solver.solveWithGuess(f, initial);
            solutionIt->_DOFsPtr = solutionIt->_DOFs.data() - findFirstStartTetrahedronTag(regionsStartTetrahedronsTags) * Basis::N_FUNCTIONS;

            printf("Solving slae finished\n");
            printf("Estimated error %e; Iterations count %zu\n", solver.error(), solver.iterations());

#if DEBUG_SHOW_SLAE
            std::cout << "Solution" << std::endl;
            std::cout << solutionIt->_DOFs << std::endl;
#endif

            //std::cout << "Solution" << std::endl;
            //std::cout << solutionIt->_DOFs << std::endl;
            //std::cout << "Solution" << std::endl;
            //std::cout << solutionIt->_DOFs << std::endl;

            double err = computeEnergyError((double(*)[Basis::N_FUNCTIONS])(solutionIt->_DOFs.data()),
                nRegions,
                regionsMaterialPhases,
                regionsStartTetrahedronsIndexes,
                nodes,
                (size_t(*)[constants::tetrahedron::N_NODES])tetNodesTag,
#ifdef INITIAL
                dt);
#else
                t);
#endif

            printf("Energy error: %e\n", err);


            err = computeDirichletEnergyError(*solutionIt,
                boundaries,
                nBoundaries,
                tetBaseFacesIndexes,
                tetNeigbourFacesIndexes,
                surfacesFacesStartIndexes,
                regionsMaterialPhases,
                penalty,
                calculationBuffer,
                regionStartTetrahedronIndexIt,
                nodes,
                (size_t(*)[constants::tetrahedron::N_NODES])tetNodesTag);

            printf("Dirichlet energy error: %e\n", err);

            for (unsigned int i = 0; i < nNonconformInterfaces; ++i)
            {
                free(interfacesFragmentsTrianglesIndexes[i]);
                free(nonconformCrossAdjusments[i]);
            }

            free(nodes);
            free(tetFacesIndexes);
            free(tetNodesTag);
            free(bilinearAdjusments);
            free(transpLocalJacobianMatrixies);
            free(crossBilinearAdjusments);

            return err;
        }

#ifdef INITIAL
        void computeFrontNodesInitialMovements(MaterialPhase solidMaterialsPhase,
                                               MaterialPhase liquidMaterialsPhase,
                                               const double dt,
                                               const double latentHeat,
                                               const Coordinates* normalIt,
                                               const unsigned int nFrontNodes,
                                               const Coordinates* frontNodesIt,
                                               Coordinates* movementIt)
        {
            double commonMultiplier = dt / latentHeat;

            Coordinates gradientSolidSide, gradientLiquidSide;
            for (size_t i = 0; i < nFrontNodes; ++i)
            {
                StefanTask::initialConditionGradient<MaterialPhase::SOLID>(*frontNodesIt, gradientSolidSide);
                StefanTask::initialConditionGradient<MaterialPhase::LIQUID>(*frontNodesIt, gradientLiquidSide);
                double flowSolidSide = (gradientSolidSide.x * normalIt->x + gradientSolidSide.y * normalIt->y + gradientSolidSide.z * normalIt->z);
                double flowLiquidSide = -(gradientLiquidSide.x * normalIt->x + gradientLiquidSide.y * normalIt->y + gradientLiquidSide.z * normalIt->z);
                double moveCoeff = commonMultiplier * (solidMaterialsPhase.thermalConductivity * flowSolidSide + liquidMaterialsPhase.thermalConductivity * flowLiquidSide);
                movementIt->x = moveCoeff * normalIt->x;
                movementIt->y = moveCoeff * normalIt->y;
                movementIt->z = moveCoeff * normalIt->z;

                ++movementIt;
                ++frontNodesIt;
                ++normalIt;
            }
        }
#else
        uint8_t findClosestTetrahedronPointIndex(const Coordinates& point, const Coordinates* tetrahedronPointIt)
        {
            double pointsMetric, pointsMinMetric;
            pointsMinMetric = abs(point.x - tetrahedronPointIt->x) + abs(point.y - tetrahedronPointIt->y) + abs(point.z - tetrahedronPointIt->z);
            uint8_t iClosestPoint = 0;

            for (uint8_t i = 1; i < constants::tetrahedron::N_NODES; ++i)
            {
                ++tetrahedronPointIt;

                pointsMetric = abs(point.x - tetrahedronPointIt->x) + abs(point.y - tetrahedronPointIt->y) + abs(point.z - tetrahedronPointIt->z);
                if (pointsMetric < pointsMinMetric)
                {
                    pointsMinMetric = pointsMetric;
                    iClosestPoint = i;
                }
            }

            return iClosestPoint;
        }

        void computeFrontNodesMovements(const Solution& solution,
                                        int solidRegionTag,
                                        int liquidRegionTag,
                                        MaterialPhase solidMaterialsPhase,
                                        MaterialPhase liquidMaterialsPhase,
                                        const double dt,
                                        const double latentHeat,
                                        const Coordinates* normalIt,
                                        const unsigned int nFrontNodes,
                                        const Coordinates* frontNodesIt,
                                        Coordinates* movements)
        {
            LocalCoordinates3D localGradient;
            Coordinates gradient;

            double commonMultiplier = dt / latentHeat;
            LocalCoordinates3D tetrahedronMainLocalPoints[4] = { {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
            uint8_t iLocalNode;

            size_t elementsTagsStaticBuffer[ELEMENTS_TAGS_BUFFER_MAX_SIZE];
            size_t* elementsTags = elementsTagsStaticBuffer;
            uint8_t elementsTagsBufferSize = ELEMENTS_TAGS_BUFFER_MAX_SIZE;
            bool usingDynamicBuffer = false;

            size_t tetrahedronNodeTags[constants::tetrahedron::N_NODES];
            Coordinates tetrahedronNodes[constants::tetrahedron::N_NODES];
            //size_t nodeTag;

            uint8_t nElements;
            int entityTag;

            double jacobianMatrix[LocalCoordinates3D::COUNT * Coordinates::COUNT];
            double transpLocalJacobianMatrix[LocalCoordinates3D::COUNT * Coordinates::COUNT];

            Coordinates gradientSolidSideSum, gradientLiquidSideSum;
            uint8_t nElementSolidSide, nElementLiquidSide;

            for (size_t i = 0; i < nFrontNodes; ++i)
            {
                //gmsh::model::mesh::getNodeByCoordinates(frontNodesIt->x, frontNodesIt->y, frontNodesIt->z, &nodeTag);

                if (gmsh::model::mesh::get3DElementsByCoordinates(frontNodesIt->x, frontNodesIt->y, frontNodesIt->z, elementsTagsBufferSize, elementsTags, &nElements) == 1)
                {
                    if (usingDynamicBuffer)
                    {
                        free(elementsTags);
                    }
                    else
                    {
                        usingDynamicBuffer = true;
                    }
                    elementsTagsBufferSize = nElements;
                    elementsTags = (size_t*)malloc(ELEMENTS_TAGS_BUFFER_MAX_SIZE * sizeof(size_t));
                    gmsh::model::mesh::get3DElementsByCoordinates(frontNodesIt->x, frontNodesIt->y, frontNodesIt->z, elementsTagsBufferSize, elementsTags, &nElements);
                }

                gradientSolidSideSum.x = 0;
                gradientSolidSideSum.y = 0;
                gradientSolidSideSum.z = 0;

                gradientLiquidSideSum.x = 0;
                gradientLiquidSideSum.y = 0;
                gradientLiquidSideSum.z = 0;

                nElementSolidSide = 0;
                nElementLiquidSide = 0;

                for (uint8_t j = 0; j < nElements; ++j)
                {
                    gmsh::model::mesh::get3DElement(elementsTags[j], tetrahedronNodeTags, (double*)tetrahedronNodes, &entityTag);
                    iLocalNode = findClosestTetrahedronPointIndex(*frontNodesIt, tetrahedronNodes);

                    solution.compute(elementsTags[j], tetrahedronMainLocalPoints[iLocalNode], localGradient);

                    double det = CoordinatesFunctions::computeJacobianMatrix(tetrahedronNodes, jacobianMatrix);
                    //CoordinatesFunctions::computeTranspLocalJacobianMatrix(jacobianMatrix, det, transpLocalJacobianMatrix);
                    CoordinatesFunctions::computeTranspLocalJacobianMatrixTemplate(jacobianMatrix, transpLocalJacobianMatrix);

                    CoordinatesFunctions::translate(transpLocalJacobianMatrix, localGradient, gradient);
                    gradient.x /= det;
                    gradient.y /= det;
                    gradient.z /= det;

                    if (entityTag == solidRegionTag)
                    {
                        gradientSolidSideSum.x += gradient.x;
                        gradientSolidSideSum.y += gradient.y;
                        gradientSolidSideSum.z += gradient.x;

                        ++nElementSolidSide;
                    }
                    else
                    {
                        gradientLiquidSideSum.x += gradient.x;
                        gradientLiquidSideSum.y += gradient.y;
                        gradientLiquidSideSum.z += gradient.x;

                        ++nElementLiquidSide;
                    }
                }

                double flowSolidSide = (gradientSolidSideSum.x * normalIt->x + gradientSolidSideSum.y * normalIt->y + gradientSolidSideSum.z * normalIt->z) / nElementSolidSide;
                double flowLiquidSide = -(gradientLiquidSideSum.x * normalIt->x + gradientLiquidSideSum.y * normalIt->y + gradientLiquidSideSum.z * normalIt->z) / nElementLiquidSide;

                double moveCoeff = commonMultiplier * (solidMaterialsPhase.thermalConductivity * flowSolidSide + liquidMaterialsPhase.thermalConductivity * flowLiquidSide);

                //moveCoeff = 0.1;
                movements->x = moveCoeff * normalIt->x;
                movements->y = moveCoeff * normalIt->y;
                movements->z = moveCoeff * normalIt->z;

                ++movements;
                ++frontNodesIt;
                ++normalIt;
            }

            if (usingDynamicBuffer)
            {
                free(elementsTags);
            }
        }
#endif
}

#ifndef NO_REPEAT
#define NO_REPEAT
#define INITIAL
#include __FILE__
#endif