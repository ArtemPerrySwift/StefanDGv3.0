#include "Solution.h"
#include "Bases.h"

namespace DG
{
    void Solution::computeByElementIndex(const size_t elementIndex, const uint8_t faceLocalIndex, const LocalCoordinates2D* LocalPoint2DIt, const uint8_t nPoints, double* valueIt) const
    {
        const double* dofs = _DOFs.data() + LinearLagrangeBasis::N_FUNCTIONS * elementIndex;
        switch (faceLocalIndex)
        {
        case 0:
        {
            for (uint8_t i = 0; i < nPoints; ++i)
            {
                *valueIt = LinearLagrangeBasis::computeOnFace0(*LocalPoint2DIt, dofs);
                ++LocalPoint2DIt;
                ++valueIt;
            }
            break;
        }
        case 1:
        {
            for (uint8_t i = 0; i < nPoints; ++i)
            {
                *valueIt = LinearLagrangeBasis::computeOnFace1(*LocalPoint2DIt, dofs);
                ++LocalPoint2DIt;
                ++valueIt;
            }
            break;
        }
        case 2:
        {
            for (uint8_t i = 0; i < nPoints; ++i)
            {
                *valueIt = LinearLagrangeBasis::computeOnFace2(*LocalPoint2DIt, dofs);
                ++LocalPoint2DIt;
                ++valueIt;
            }
            break;
        }
        case 3:
        {
            for (uint8_t i = 0; i < nPoints; ++i)
            {
                *valueIt = LinearLagrangeBasis::computeOnFace3(*LocalPoint2DIt, dofs);
                ++LocalPoint2DIt;
                ++valueIt;
            }
            break;
        }
        }
    }
    double Solution::computeByElementIndex(const size_t elementIndex, const LocalCoordinates3D LocalPoint3D) const
    {
        return  LinearLagrangeBasis::compute(LocalPoint3D, _DOFs.data() + LinearLagrangeBasis::N_FUNCTIONS * elementIndex);
    }
    double Solution::compute(const size_t elementTag, const LocalCoordinates3D LocalPoint3D) const
    {
        return LinearLagrangeBasis::compute(LocalPoint3D, _DOFsPtr + LinearLagrangeBasis::N_FUNCTIONS * elementTag);
    }

    void Solution::compute(const size_t elementTag, const LocalCoordinates3D LocalPoint3D, LocalCoordinates3D& gradient) const
    {
        LinearLagrangeBasis::compute(LocalPoint3D, _DOFsPtr + LinearLagrangeBasis::N_FUNCTIONS * elementTag, gradient);
    }

    void Solution::clear()
    {
        _DOFs.resize(0);
        _DOFsPtr = nullptr;
    }

    const double* Solution::getDOFs() const
    {
        return _DOFs.data();
    }
}
