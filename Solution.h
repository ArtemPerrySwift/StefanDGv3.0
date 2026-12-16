#pragma once
#include <Eigen/IterativeLinearSolvers>
#include "Solver.h"

namespace DG
{
	class Solution
	{
	public:
		friend double solveInitialStefanTask(const unsigned int nRegions,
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

		friend double solveStefanTask(const unsigned int nRegions,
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

		void computeByElementIndex(const size_t elementIndex, const uint8_t faceLocalIndex, const LocalCoordinates2D* LocalPoint2DIt, const uint8_t nPoints, double* valueIt) const;
		double computeByElementIndex(const size_t elementIndex, const LocalCoordinates3D LocalPoint3D) const;
		double compute(const size_t elementTag, const LocalCoordinates3D LocalPoint3D) const;
		void compute(const size_t elementTag, const LocalCoordinates3D LocalPoint3D, LocalCoordinates3D& gradient) const;
		void clear();
		const double* getDOFs() const;

		Solution() = default;
	private:
		Eigen::VectorXd _DOFs;
		double* _DOFsPtr;
	};
}


