#pragma once
#include "Bases.h"
#include "Model.h"

namespace DG
{
	class Solution;

	using Basis = LinearLagrangeBasis;
	const size_t MAX_ITERATIONS = 100'000;

	void initSolver();
	void finalizeSolver();

	double* computeInitialDOFsForStefanTask(const unsigned int nRegions,
		const MaterialPhase* const regionsMaterialPhases[],
		size_t* regionsStartTetrahedronsIndexes);

	void computeFrontNodesInitialMovements(MaterialPhase solidMaterialsPhase,
		MaterialPhase liquidMaterialsPhase,
		const double dt,
		const double latentHeat,
		const Coordinates* normalIt,
		const unsigned int nFrontNodes,
		const Coordinates* frontNodesIt,
		Coordinates* movementIt);
	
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
		Coordinates* movements);
	
	double solveInitialStefanTask(const unsigned int nRegions,
		const MaterialPhase* const regionsMaterialPhases[],
		const Boundary boundaries[],
		const unsigned int nBoundaries,
		const NonconformInterface nonconformInterfaces[],
		const unsigned int nNonconformInterfaces,
		const double dt,
		const double penalty,
		void* calculationBuffer,
		void* additionalBuffer,
		Solution* solutionIt);
	
	
	double solveStefanTask(const unsigned int nRegions,
		const MaterialPhase* const regionsMaterialPhases[],
		const Boundary boundaries[],
		const unsigned int nBoundaries,
		const NonconformInterface nonconformInterfaces[],
		const unsigned int nNonconformInterfaces,
		const double t,
		const double dt,
		const double penalty,
		const char* currentSolutionModelName,
		const Solution& previousSolution,
		const char* previousSolutionModelName,
		void* calculationBuffer,
		void* additionalBuffer,
		Solution* solutionIt);

}



