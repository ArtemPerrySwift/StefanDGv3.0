#define _CRT_SECURE_NO_WARNINGS
#define GMSH_DLL
#include "gmsh.h"
#include <iostream>
#include <cstdio>
//#include "DG.h"
#include "Solver.h"
#include "Solution.h"
#include "Boundary.h"
#include "Model.h"
#include "StefanTask.h"

const char timeMeshFileName[] = "TimeMesh.txt";
const char gmshInitialModelName[] = "Stefan";
//const char gmshInitialModelFileName[] = "./models/Stefan.geo";
//const char gmshInitialModelFileName[] = "./models/Stefan_conform.xao";

const char gmshBaseModelFileName[] = "./models/FrontPoints.geo";
const char gmshMergeModelFileName[] = "./models/FrontPointsMerge.geo";

//const char gmshBaseModelFileName[] = "./models/StefanNonconformBase.geo";
//const char gmshMergeModelFileName[] = "./models/StefanNonconformMerge.geo";

const unsigned int MAX_ITER = 1'000;
const double SIMPLE_ITER_EPS = 1e-5;
const double RELAX_PARAM = 1.0;

enum Error {
	OPENING_TIME_FILE = 1,
	READING_TIME_PARAMETERS,
	ZERO_TIME_INTERVALS_COUNT,
	OPENING_PARAMETER_FILE,
	READING_PARAMETER,
	READING_MODEL
};

static uint8_t readTimeParameters(double* tMin, double* tMax, size_t* nTIntervals)
{
	FILE* timeFile = fopen(timeMeshFileName, "r");

	if (timeFile == NULL)
	{
		printf("Error: unable to open file %s \n", timeMeshFileName);
		return Error::OPENING_TIME_FILE;
	}

	if (fscanf(timeFile, "%lf %lf %zu", tMin, tMax, nTIntervals) != 3)
	{
		printf("Error: unable to read time parameters in file %s\n", timeMeshFileName);
		fclose(timeFile);
		return Error::READING_TIME_PARAMETERS;
	}

	if (*nTIntervals == 0)
	{
		return ZERO_TIME_INTERVALS_COUNT;
	}

	return 0;
}

static uint8_t readParameter(const char parameterName[], const char parameterFileName[], double* parameter)
{
	FILE* penaltyFile = fopen(parameterFileName, "r");

	if (penaltyFile == NULL)
	{
		printf("Error: unable to open file %s \n", parameterFileName);
		return Error::OPENING_PARAMETER_FILE;
	}

	if (fscanf(penaltyFile, "%lf", parameter) != 1)
	{
		printf("Error: unable to read %s in file %s\n", parameterName, parameterFileName);
		return Error::READING_PARAMETER;
	}

	fclose(penaltyFile);
	return 0;
}

static double computeMovementsDiffrenceNorm(const Coordinates movementsCurrent[], const Coordinates movementsPrevious[], const unsigned int nMovements)
{
	double sum = 0.0;
	double currenMovementNorm;
	Coordinates movementDiffrence;
	for (unsigned int i = 0; i < nMovements; ++i)
	{
		movementDiffrence.x = movementsCurrent->x - movementsPrevious->x;
		movementDiffrence.y = movementsCurrent->y - movementsPrevious->y;
		movementDiffrence.z = movementsCurrent->z - movementsPrevious->z;

		currenMovementNorm = sqrt(movementsCurrent->x * movementsCurrent->x + movementsCurrent->y * movementsCurrent->y + movementsCurrent->z * movementsCurrent->z);

		sum += sqrt(movementDiffrence.x * movementDiffrence.x + movementDiffrence.y * movementDiffrence.y + movementDiffrence.z * movementDiffrence.z) / currenMovementNorm;
		++movementsCurrent;
		++movementsPrevious;
	}

	return sum / nMovements;
}

static void sumMovements(const Coordinates addMovements1[], const Coordinates addMovements2[], const unsigned int nMovements, Coordinates outMovements[])
{
	for (unsigned int i = 0; i < nMovements; ++i)
	{
		outMovements->x = addMovements1->x + addMovements2->x;
		outMovements->y = addMovements1->y + addMovements2->y;
		outMovements->z = addMovements1->z + addMovements2->z;

		++outMovements;
		++addMovements1;
		++addMovements2;
	}
}

static void applyRelaxationOnMovements(Coordinates movements[], const unsigned int nMovements)
{
	for (unsigned int i = 0; i < nMovements; ++i)
	{
		movements->x *= RELAX_PARAM;
		movements->y *= RELAX_PARAM;
		movements->z *= RELAX_PARAM;

		++movements;
	}
}

static uint8_t test()
{
	double penalty;
	uint8_t err = readParameter("Penalty", "Penalty.txt", &penalty);
	if (err)
	{
		return err;
	}

	gmsh::initialize();
	gmsh::option::setNumber("General.Verbosity", 0);

	//const char gmshFilePath[] = "./models/two_elements_occ.geo";
	const char gmshFilePath[] = "./models/two_elements_nonconformal.geo";
	//const char gmshFilePath[] = "./models/Stefan_conform.geo";
	//const char gmshFilePath[] = "./models/BoxGeo.geo";
	//const char gmshFilePath[] = "./models/StefanConfromOCC.geo";
	//const char gmshFilePath[] = "./models/box_occ.geo";
	//const char gmshFilePath[] = "./models/one_element_occ.geo";
	const char gmshModelName[] = "Test";
	//gmsh::open(gmshFilePath);
	gmsh::model::add(gmshModelName);

	gmsh::merge(gmshFilePath);
	//gmsh::open("./Models/one_element_occ.geo");
	//gmsh::open("./Models/two_elements_occ.geo");
	//gmsh::open("./Models/box_occ.geo");
	//gmsh::open("./models/two_elements_nonconformal.geo");
	

	Model model;
	if (model.initilizeByCurrentGMSHModel() != Model::Error::NO_ERRORS)
	{
		gmsh::finalize();
		return 1;
	}
	//gmsh::model::occ::synchronize();
	//gmsh::model::geo::synchronize();
	gmsh::vectorpair vectp = { {0, 7}, {0, 2}, {0, 6}, {0, 3} };
	//gmsh::vectorpair vectp = { {2, 1}};
	/*vectp.resize(nFrontNodes);
	for (size_t j = 0; j < nFrontNodes; ++j)
	{
		vectp[j] = { 0, frontNodeTags[j] };
	}*/
	//int frontNodeTags[] = {7, 2, 6, 3};
	//Coordinates frontNodes[] = { {1.1, 0, 1}, {1.1, 0, 0}, {1.1, 1, 1}, {1.1, 1, 0} };
	//gmsh::model::setNodes(frontNodeTags, 4, (double(*)[3])frontNodes);
	//gmsh::model::occ::translate(vectp, 0.1, 0.0, 0.0);
	//gmsh::model::occ::synchronize();
	//gmsh::model::mesh::generate();
	
	size_t* modelMemoryBuffer = (size_t*)malloc((3 * (model.nRegions + 1) + model.nBoundaries + 1) * sizeof(size_t) +
		2 * model.nRegions * sizeof(double*) +
		model.nNonconformInterfaces * sizeof(unsigned int*) +
		model.nNonconformInterfaces * sizeof(unsigned int) +
		model.nNonconformInterfaces * sizeof(double*));

	double* calculationBuffer = (double*)malloc(1024 * sizeof(double));

	DG::initSolver();
	gmsh::model::mesh::generate();

	DG::Solution solution;
	DG::solveInitialStefanTask(model.nRegions,
		model.regionsMaterialPhases,
		model.boundaries,
		model.nBoundaries,
		model.nonconformInterfaces,
		model.nNonconformInterfaces,
		1.0,
		penalty,
		calculationBuffer,
		modelMemoryBuffer,
		&solution);

	int viewTag = gmsh::view::add(gmshModelName);
	gmsh::view::addTetrahedronsNodesData(viewTag, 0, gmshModelName, solution.getDOFs(), 0.0);

	/*
	const char gmshModel1Name[] = "Test1";
	gmsh::model::add(gmshModel1Name);
	gmsh::merge(gmshFilePath);
	gmsh::model::mesh::generate();
	
	
	DG::Solution solution2;
	DG::solveStefanTask(model.nRegions,
					    model.regionsMaterialPhases,
					    model.boundaries,
					    model.nBoundaries,
					    model.nonconformInterfaces,
					    model.nNonconformInterfaces,
					    2.0,
					    1.0,
					    penalty,
					    gmshModelName,
					    solution,
					    gmshModel1Name,
					    calculationBuffer,
					    modelMemoryBuffer,
					    &solution2);
	
	solution2.clear();
	//*/
	//solution.clear();


	gmsh::fltk::run();
	gmsh::finalize();
}

//static uint8_t testDirichlet()
//{
//	gmsh::initialize();
//	gmsh::option::setNumber("General.Verbosity", 0);
//	gmsh::model::add(gmshInitialModelName);
//	gmsh::merge(gmshBaseModelFileName);
//
//	int* frontsPointsTags;
//	Coordinates* baseFrontsPoints;
//	unsigned int* frontsPointsStartIndexes;
//	unsigned int nFronts;
//	Model::getFronts(frontsPointsTags, baseFrontsPoints, frontsPointsStartIndexes, nFronts);
//
//	Model model;
//	if (model.initilizeByCurrentGMSHModel() != Model::Error::NO_ERRORS)
//	{
//		gmsh::finalize();
//		return 1;
//	}
//
//	const size_t nTIntervals = 1;
//	const double tMin = 0;
//	const double tMax = 1;
//	const size_t nTSteps = nTIntervals + 1;
//	double dt = (tMax - tMin) / nTIntervals;
//
//	const Boundary* frontBoundary = model.boundaries;
//	while (frontBoundary->condition->macroType != Boundary::Condition::MacroType::STEFAN_V)
//	{
//		++frontBoundary;
//	}
//
//	int solidRegionTag, liquidRegionTag;
//	const MaterialPhase* solidMaterialsPhase, * liquidMaterialsPhase;
//
//	if (model.regionsMaterialPhases[frontBoundary->regionsIndexes[0]]->state == MaterialPhase::SOLID)
//	{
//		solidRegionTag = model.regionsTags[frontBoundary->regionsIndexes[0]];
//		liquidRegionTag = model.regionsTags[frontBoundary->regionsIndexes[1]];
//		solidMaterialsPhase = model.regionsMaterialPhases[frontBoundary->regionsIndexes[0]];
//		liquidMaterialsPhase = model.regionsMaterialPhases[frontBoundary->regionsIndexes[1]];
//	}
//	else
//	{
//		solidRegionTag = model.regionsTags[frontBoundary->regionsIndexes[1]];
//		liquidRegionTag = model.regionsTags[frontBoundary->regionsIndexes[0]];
//		solidMaterialsPhase = model.regionsMaterialPhases[frontBoundary->regionsIndexes[1]];
//		liquidMaterialsPhase = model.regionsMaterialPhases[frontBoundary->regionsIndexes[0]];
//	}
//
//	size_t memoryBufferSize = (3 * (model.nRegions + 1) + model.nBoundaries + 1) * sizeof(size_t) +
//		2 * model.nRegions * sizeof(double*) +
//		model.nNonconformInterfaces * sizeof(unsigned int*) +
//		model.nNonconformInterfaces * sizeof(unsigned int) +
//		model.nNonconformInterfaces * sizeof(double*);
//	size_t* modelMemoryBuffer = (size_t*)malloc((3 * (model.nRegions + 1) + model.nBoundaries + 1) * sizeof(size_t) +
//		2 * model.nRegions * sizeof(double*) +
//		model.nNonconformInterfaces * sizeof(unsigned int*) +
//		model.nNonconformInterfaces * sizeof(unsigned int) +
//		model.nNonconformInterfaces * sizeof(double*));
//
//	double* calculationBuffer = (double*)malloc(1024 * sizeof(double));
//	gmsh::model::mesh::generate();
//	double* initialDOFs = DG::computeInitialDOFsForStefanTask(model.nRegions, model.regionsMaterialPhases, modelMemoryBuffer);
//	int viewTag = gmsh::view::add(gmshInitialModelName);
//	gmsh::view::addTetrahedronsNodesData(viewTag, 0, gmshInitialModelName, initialDOFs, tMin);
//	free(initialDOFs);
//
//	char* modelNamesBuffer = (char*)malloc(2 * (sizeof(gmshInitialModelName) + (int)floor(log10(nTIntervals)) + 2));
//	char* gmshPreviousModelName = modelNamesBuffer;
//	char* gmshModelName = gmshPreviousModelName + sizeof(gmshInitialModelName) + (int)floor(log10(nTIntervals)) + 2;
//
//	strcpy(gmshPreviousModelName, gmshInitialModelName);
//	strcpy(gmshModelName, gmshInitialModelName);
//
//	strcpy(gmshModelName + sizeof(gmshInitialModelName) - 1, "_1");
//
//	unsigned int nFrontsNodes = frontsPointsStartIndexes[nFronts];
//
//	Coordinates* frontsBuffer = (Coordinates*)malloc(6 * nFrontsNodes * sizeof(Coordinates));
//	Coordinates* frontPoints = frontsBuffer;
//	Coordinates* frontPointsCurrentMovements = frontPoints + nFrontsNodes;
//	Coordinates* frontPointsPreviousMovements = frontPointsCurrentMovements + nFrontsNodes;
//	Coordinates* frontPointsMovements = frontPointsPreviousMovements + nFrontsNodes;
//	Coordinates* frontPointsMovementsBuffer = frontPointsMovements + nFrontsNodes;
//	Coordinates* frontNormals = frontPointsMovementsBuffer + nFrontsNodes;
//
//	gmsh::model::getNormals(model.frontTag, (double*)baseFrontsPoints, nFrontsNodes, (double*)frontNormals);
//
//	DG::computeFrontNodesInitialMovements(*solidMaterialsPhase, *liquidMaterialsPhase, dt, latentHeat, frontNormals, nFrontsNodes, baseFrontsPoints, frontPointsCurrentMovements);
//
//	gmsh::model::add(gmshModelName);
//	gmsh::merge(gmshBaseModelFileName);
//	Model::movePoints(frontsPointsTags, nFrontsNodes, baseFrontsPoints, frontPointsCurrentMovements, frontPoints);
//	gmsh::merge(gmshMergeModelFileName);
//
//	gmsh::model::mesh::generate();
//
//	DG::initSolver();
//
//	DG::Solution solutions[2];
//
//	DG::Solution* previousSolution = solutions;
//	DG::Solution* currentSolution = solutions + 1;
//
//	DG::solveInitialStefanTask(model.nRegions,
//		model.regionsMaterialPhases,
//		model.boundaries,
//		model.nBoundaries,
//		model.nonconformInterfaces,
//		model.nNonconformInterfaces,
//		dt,
//		penalty,
//		calculationBuffer,
//		modelMemoryBuffer,
//		currentSolution);
//}

static void computeAverageFrontPosition(const Coordinates* pointIt, const unsigned int nPoints, Coordinates& avrFrontPosition)
{
	Coordinates sumPoint = {0.0, 0.0, 0.0};
	for (unsigned int i = 0; i < nPoints; ++i)
	{
		sumPoint.x += pointIt->x;
		sumPoint.y += pointIt->y;
		sumPoint.z += pointIt->z;

		++pointIt;
	}

	avrFrontPosition.x = sumPoint.x / nPoints;
	avrFrontPosition.y = sumPoint.y / nPoints;
	avrFrontPosition.z = sumPoint.z / nPoints;
}

static double computeAverageFrontPositionError(const Coordinates* basePointIt, const Coordinates* pointIt, const unsigned int nPoints, double t)
{

	double err = 0.0;
	double localErr;
	double coordinateErr;
	double analitical = StefanTask::analyticalFrontPosition(t);
	for (unsigned int i = 0; i < nPoints; ++i)
	{
		printf("X front: %lf; analytical: %lf;\n", pointIt->x, analitical);
		coordinateErr = pointIt->x - StefanTask::analyticalFrontPosition(t);
		printf("X error: %lf; ", coordinateErr);
		localErr = coordinateErr * coordinateErr;
		coordinateErr = pointIt->y - basePointIt->y;
		printf("Y error: %lf; ", coordinateErr);
		localErr += coordinateErr * coordinateErr;
		coordinateErr = pointIt->z - basePointIt->z;
		printf("Z error: %lf;\n", coordinateErr);
		localErr += coordinateErr * coordinateErr;
		printf("Local error: %lf;\n", sqrt(localErr));
		err += sqrt(localErr);
		++pointIt;
		++basePointIt;
	}

	return err / nPoints;
}

int main()
{
	//test();
	//return 0;
	double tMin, tMax;
	size_t nTIntervals;

	uint8_t err = readTimeParameters(&tMin, &tMax, &nTIntervals);
	if (err)
	{
		return err;
	}

	double penalty;
	err = readParameter("Penalty", "Penalty.txt", &penalty);
	if (err)
	{
		return err;
	}

	double latentHeat;
	err = readParameter("LatentHeat", "LatentHeat.txt", &latentHeat);
	if (err)
	{
		return err;
	}

	gmsh::initialize();
	gmsh::option::setNumber("General.Verbosity", 0);
	gmsh::model::add(gmshInitialModelName);
	gmsh::merge(gmshBaseModelFileName);

	int* frontsPointsTags;
	Coordinates* baseFrontsPoints;
	unsigned int* frontsPointsStartIndexes;
	unsigned int nFronts;
	Model::getFronts(frontsPointsTags, baseFrontsPoints, frontsPointsStartIndexes, nFronts);

	unsigned int nFrontsNodes = frontsPointsStartIndexes[nFronts];
	
	Coordinates* frontsBuffer = (Coordinates*)malloc(6 * nFrontsNodes * sizeof(Coordinates));
	Coordinates* frontPoints = frontsBuffer;
	Coordinates* frontPointsCurrentMovements = frontPoints + nFrontsNodes;
	Coordinates* frontPointsPreviousMovements = frontPointsCurrentMovements + nFrontsNodes;
	Coordinates* frontPointsMovements = frontPointsPreviousMovements + nFrontsNodes;
	Coordinates* frontPointsMovementsBuffer = frontPointsMovements + nFrontsNodes;
	Coordinates* frontNormals = frontPointsMovementsBuffer + nFrontsNodes;

	gmsh::merge(gmshMergeModelFileName);

	Model model;
	if (model.initilizeByCurrentGMSHModel() != Model::Error::NO_ERRORS)
	{
		gmsh::finalize();
		return 1;
	}

	const size_t nTSteps = nTIntervals + 1;
	double dt = (tMax - tMin) / nTIntervals;

	const Boundary* frontBoundary = model.boundaries;
	while (frontBoundary->condition->macroType != Boundary::Condition::MacroType::STEFAN_V)
	{
		++frontBoundary;
	}

	int solidRegionTag, liquidRegionTag;
	const MaterialPhase* solidMaterialsPhase, * liquidMaterialsPhase;

	if (model.regionsMaterialPhases[frontBoundary->regionsIndexes[0]]->state == MaterialPhase::SOLID)
	{
		solidRegionTag = model.regionsTags[frontBoundary->regionsIndexes[0]];
		liquidRegionTag = model.regionsTags[frontBoundary->regionsIndexes[1]];
		solidMaterialsPhase = model.regionsMaterialPhases[frontBoundary->regionsIndexes[0]];
		liquidMaterialsPhase = model.regionsMaterialPhases[frontBoundary->regionsIndexes[1]];
	}
	else
	{
		solidRegionTag = model.regionsTags[frontBoundary->regionsIndexes[1]];
		liquidRegionTag = model.regionsTags[frontBoundary->regionsIndexes[0]];
		solidMaterialsPhase = model.regionsMaterialPhases[frontBoundary->regionsIndexes[1]];
		liquidMaterialsPhase = model.regionsMaterialPhases[frontBoundary->regionsIndexes[0]];
	}

	size_t memoryBufferSize = (3 * (model.nRegions + 1) + model.nBoundaries + 1) * sizeof(size_t) +
							  2 * model.nRegions * sizeof(double*) +
							  model.nNonconformInterfaces * sizeof(unsigned int*) +
							  model.nNonconformInterfaces * sizeof(unsigned int) +
							  model.nNonconformInterfaces * sizeof(double*);
	size_t* modelMemoryBuffer = (size_t*)malloc((3 * (model.nRegions + 1) + model.nBoundaries + 1) * sizeof(size_t) + 
												 2* model.nRegions * sizeof(double*) + 
												 model.nNonconformInterfaces * sizeof(unsigned int*) +
												 model.nNonconformInterfaces * sizeof(unsigned int) +
												 model.nNonconformInterfaces * sizeof(double*));

	double* calculationBuffer = (double*)malloc(1024 * sizeof(double));
	gmsh::model::mesh::generate();
	double* initialDOFs = DG::computeInitialDOFsForStefanTask(model.nRegions, model.regionsMaterialPhases, modelMemoryBuffer);
	int viewTag = gmsh::view::add(gmshInitialModelName);
	gmsh::view::addTetrahedronsNodesData(viewTag, 0, gmshInitialModelName, initialDOFs, tMin);
	free(initialDOFs);

	char* modelNamesBuffer = (char*)malloc(2 * (sizeof(gmshInitialModelName) + (int)floor(log10(nTIntervals)) + 2));
	char* gmshPreviousModelName = modelNamesBuffer;
	char* gmshModelName = gmshPreviousModelName + sizeof(gmshInitialModelName) + (int)floor(log10(nTIntervals)) + 2;

	strcpy(gmshPreviousModelName, gmshInitialModelName);
	strcpy(gmshModelName, gmshInitialModelName);

	strcpy(gmshModelName + sizeof(gmshInitialModelName) - 1, "_1");

	gmsh::model::getNormals(model.frontTag, (double*)baseFrontsPoints, nFrontsNodes, (double*)frontNormals);

	DG::computeFrontNodesInitialMovements(*solidMaterialsPhase, *liquidMaterialsPhase, dt, latentHeat, frontNormals, nFrontsNodes, baseFrontsPoints, frontPointsCurrentMovements);

	gmsh::model::add(gmshModelName);
	gmsh::merge(gmshBaseModelFileName);
	Model::movePoints(frontsPointsTags, nFrontsNodes, baseFrontsPoints, frontPointsCurrentMovements, frontPoints);

	printf("Front position error: %e\n", computeAverageFrontPositionError(baseFrontsPoints, frontPoints, nFrontsNodes, dt));

	gmsh::merge(gmshMergeModelFileName);

	gmsh::model::mesh::generate();

	DG::initSolver();

	DG::Solution solutions[2];

	DG::Solution* previousSolution = solutions;
	DG::Solution* currentSolution = solutions + 1;

	DG::solveInitialStefanTask(model.nRegions,
							  model.regionsMaterialPhases,
							  model.boundaries,
							  model.nBoundaries,
							  model.nonconformInterfaces,
							  model.nNonconformInterfaces,
							  dt,
							  penalty,
							  calculationBuffer,
							  modelMemoryBuffer,
							  currentSolution);
//#define SIMPLE_ITERATION
#ifdef SIMPLE_ITERATION
	std::swap(frontPointsCurrentMovements, frontPointsPreviousMovements);
	DG::computeFrontNodesMovements(*currentSolution,
		solidRegionTag,
		liquidRegionTag,
		*solidMaterialsPhase,
		*liquidMaterialsPhase,
		dt,
		latentHeat,
		frontNormals,
		nFrontsNodes,
		frontPoints,
		frontPointsCurrentMovements);


	applyRelaxationOnMovements(frontPointsCurrentMovements, nFrontsNodes);

	double movementsDiffrenceNorm = computeMovementsDiffrenceNorm(frontPointsCurrentMovements, frontPointsPreviousMovements, nFrontsNodes);
	printf("Diffrence Norm %e\n", movementsDiffrenceNorm);

	for (unsigned int i = 0; i < MAX_ITER && movementsDiffrenceNorm > SIMPLE_ITER_EPS; ++i)
	{
		gmsh::model::remove();
		currentSolution->clear();

		gmsh::model::add(gmshModelName);
		gmsh::merge(gmshBaseModelFileName);
		Model::movePoints(frontsPointsTags, nFrontsNodes, baseFrontsPoints, frontPointsCurrentMovements, frontPoints);
		gmsh::merge(gmshMergeModelFileName);

		gmsh::model::mesh::generate();

		DG::solveInitialStefanTask(model.nRegions,
			model.regionsMaterialPhases,
			model.boundaries,
			model.nBoundaries,
			model.nonconformInterfaces,
			model.nNonconformInterfaces,
			dt,
			penalty,
			calculationBuffer,
			modelMemoryBuffer,
			currentSolution);

		std::swap(frontPointsCurrentMovements, frontPointsPreviousMovements);
		DG::computeFrontNodesMovements(*currentSolution,
			solidRegionTag,
			liquidRegionTag,
			*solidMaterialsPhase,
			*liquidMaterialsPhase,
			dt,
			latentHeat,
			frontNormals,
			nFrontsNodes,
			frontPoints,
			frontPointsCurrentMovements);

		applyRelaxationOnMovements(frontPointsCurrentMovements, nFrontsNodes);

		movementsDiffrenceNorm = computeMovementsDiffrenceNorm(frontPointsCurrentMovements, frontPointsPreviousMovements, nFrontsNodes);
		printf("Simple iteration: index %d; Diffrence Norm %e;\n", i, movementsDiffrenceNorm);
	}
#endif

	std::copy_n(frontPointsCurrentMovements, nFrontsNodes, frontPointsMovements);
	gmsh::view::addTetrahedronsNodesData(viewTag, 1, gmshModelName, currentSolution->getDOFs(), tMin + dt);

	strcpy(gmshPreviousModelName + sizeof(gmshInitialModelName) - 1, "_0");
	for (size_t i = 2; i < nTSteps; ++i)
	{
		double t = tMin + i * dt;
		printf("\nParabolic layer index %d; time %lf c;\n", i, t);
		std::swap(previousSolution, currentSolution);

		std::swap(gmshModelName, gmshPreviousModelName);
		


		gmsh::model::getNormals(model.frontTag, (double*)baseFrontsPoints, nFrontsNodes, (double*)frontNormals);

		DG::computeFrontNodesMovements(*previousSolution,
										   solidRegionTag,
										   liquidRegionTag,
										   *solidMaterialsPhase,
										   *liquidMaterialsPhase,
										   dt,
										   latentHeat,
										   frontNormals,
										   nFrontsNodes,
										   frontPoints,
										   frontPointsCurrentMovements);

		sumMovements(frontPointsMovements, frontPointsCurrentMovements, nFrontsNodes, frontPointsMovementsBuffer);

		sprintf(gmshModelName + sizeof(gmshInitialModelName), "%zu", i);
		gmsh::model::add(gmshModelName);

		gmsh::merge(gmshBaseModelFileName);
		Model::movePoints(frontsPointsTags, nFrontsNodes, baseFrontsPoints, frontPointsMovementsBuffer, frontPoints);
		printf("Front position error: %e\n", computeAverageFrontPositionError(baseFrontsPoints, frontPoints, nFrontsNodes, t));

		gmsh::merge(gmshMergeModelFileName);

		gmsh::model::mesh::generate();

		DG::solveStefanTask(model.nRegions,
						    model.regionsMaterialPhases,
						    model.boundaries,
						    model.nBoundaries,
						    model.nonconformInterfaces,
						    model.nNonconformInterfaces,
						    t,
						    dt,
						    penalty,
						    gmshModelName,
			                *previousSolution,
						    gmshPreviousModelName,
						    calculationBuffer,
						    modelMemoryBuffer,
						    currentSolution);
#ifdef SIMPLE_ITERATION
		std::swap(frontPointsCurrentMovements, frontPointsPreviousMovements);

		DG::computeFrontNodesMovements(*currentSolution,
			solidRegionTag,
			liquidRegionTag,
			*solidMaterialsPhase,
			*liquidMaterialsPhase,
			dt,
			latentHeat,
			frontNormals,
			nFrontsNodes,
			frontPoints,
			frontPointsCurrentMovements);

		applyRelaxationOnMovements(frontPointsCurrentMovements, nFrontsNodes);

		movementsDiffrenceNorm = computeMovementsDiffrenceNorm(frontPointsCurrentMovements, frontPointsPreviousMovements, nFrontsNodes);
		printf("Diffrence Norm %e\n", movementsDiffrenceNorm);

		for (unsigned int j = 0; j < MAX_ITER && movementsDiffrenceNorm > SIMPLE_ITER_EPS; ++j)
		{
			gmsh::model::remove();
			currentSolution->clear();

			gmsh::model::add(gmshModelName);
			gmsh::merge(gmshBaseModelFileName);
			sumMovements(frontPointsMovements, frontPointsCurrentMovements, nFrontsNodes, frontPointsMovementsBuffer);
			Model::movePoints(frontsPointsTags, nFrontsNodes, baseFrontsPoints, frontPointsMovementsBuffer, frontPoints);
			gmsh::merge(gmshMergeModelFileName);

			gmsh::model::mesh::generate();

			DG::solveStefanTask(model.nRegions,
				model.regionsMaterialPhases,
				model.boundaries,
				model.nBoundaries,
				model.nonconformInterfaces,
				model.nNonconformInterfaces,
				t,
				dt,
				penalty,
				gmshModelName,
				*previousSolution,
				gmshPreviousModelName,
				calculationBuffer,
				modelMemoryBuffer,
				currentSolution);

			std::swap(frontPointsCurrentMovements, frontPointsPreviousMovements);
			DG::computeFrontNodesMovements(*currentSolution,
				solidRegionTag,
				liquidRegionTag,
				*solidMaterialsPhase,
				*liquidMaterialsPhase,
				dt,
				latentHeat,
				frontNormals,
				nFrontsNodes,
				frontPoints,
				frontPointsCurrentMovements);

			applyRelaxationOnMovements(frontPointsCurrentMovements, nFrontsNodes);

			movementsDiffrenceNorm = computeMovementsDiffrenceNorm(frontPointsCurrentMovements, frontPointsPreviousMovements, nFrontsNodes);
			printf("Parabolic layer index %d;\n", i);
			printf("Simple iteration: index %d; Diffrence Norm %e;\n", j, movementsDiffrenceNorm);
		}
#endif
		std::copy_n(frontPointsMovementsBuffer, nFrontsNodes, frontPointsMovements);

		gmsh::view::addTetrahedronsNodesData(viewTag, i, gmshModelName, currentSolution->getDOFs(), t);

		previousSolution->clear();
	}

	currentSolution->clear();
	free(frontsPointsTags);
	free(baseFrontsPoints);
	free(frontsPointsStartIndexes);
	free(frontsBuffer);
	free(modelNamesBuffer);
	free(modelMemoryBuffer);
	free(calculationBuffer);

	model.clear();
	DG::finalizeSolver();

	gmsh::fltk::run();
	gmsh::finalize();

	return 0;
}

const uint8_t N_CHECK_POINTS = 4;
const uint8_t N_CHECK_POINTS_DECR = N_CHECK_POINTS - 1;
LocalCoordinates3D checkLocalPoints[N_CHECK_POINTS] = { {0.0, 0.0, 0.0 },  {1.0, 0.0, 0.0 }, {0.0, 0.1, 0.0 }, {0.0, 0.0, 0.1 } };

	//for (size_t i = 0; i < nTSteps; ++i)
	//{
		//printf("Results of DG soltion #%zu\n", i);
		//printf("%lf %lf %lf %lf\n", solutionIt->compute(0, checkLocalPoints[0]), solutionIt->compute(0, checkLocalPoints[1]), solutionIt->compute(0, checkLocalPoints[2]), solutionIt->compute(0, checkLocalPoints[3]));
	//}

	//free(solutions);
	/*
	gmsh::open("./models/Stefan.geo");
	gmsh::model::mesh::generate();


	/*gmsh::vectorpair entityesDimTags;
	gmsh::model::getEntities(entityesDimTags);

	for (auto dimTag : entityesDimTags)
	{
		std::cout << "Entity dim: " << dimTag.first << "; tag: " << dimTag.second << "; is orphan: " << (gmsh::model::isEntityOrphan(dimTag.first, dimTag.second) ? true : false) << std::endl;
	}*/

	//gmsh::model::mesh::renumberElements();

#ifdef ELEMENT_DEBUG
	std::vector<int> elementTypes;
	std::vector<std::vector<size_t>> elementTags, nodesTags;
	gmsh::model::mesh::getElements(elementTypes, elementTags, nodesTags);

	int pointType = gmsh::model::mesh::getElementType("Point", 1);
	int lineType = gmsh::model::mesh::getElementType("Line", 1);
	int triangleType = gmsh::model::mesh::getElementType("Triangle", 1);
	int tetrahedronType = gmsh::model::mesh::getElementType("Tetrahedron", 1);
	size_t elementMaxTag;
	gmsh::model::mesh::getMaxElementTag(elementMaxTag);

	size_t elementsEnd = 4281;
	for (size_t i = 1; i < elementsEnd; ++i)
	{
		int elementType, dim, entityTag;
		std::vector<size_t> elementNodesTags;
		gmsh::model::mesh::getElement(i, elementType, elementNodesTags, dim, entityTag);

		std::cout << "Element tag: " << i << "; Dimension: " << dim << "; Element type:" << elementType << "; Entity tag " << entityTag << ";" << std::endl;
	}

#endif
	/*
	gmsh::finalize();

	return 0;
}
*/