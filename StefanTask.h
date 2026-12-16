#pragma once
#include "MaterialPhase.h"
#include "Coordinates.h"

#define _USE_MATH_DEFINES
#include <math.h>

namespace StefanTask
{
    // Фаза 1: Лёд(твёрдая фаза)
    const double K_S = 2.23;       // Вт / (м * К) - теплопроводность льда
    const double RHO_S = 916.4;    // кг / м3 - плотность льда
    const double C_S = 2'046.0;      // Дж / (кг * К) - удельная теплоемкость льда
    const double ALPHA_S = sqrt(K_S / (RHO_S * C_S)); // м / с ^ 0.5 - температуропроводность льда
    const double DBL_ALPHA_S = 2 * ALPHA_S;

    // Фаза 2: Вода(жидкая фаза)
    const double K_L = 0.584;      // Вт / (м * К) - теплопроводность воды
    const double RHO_L = 999.5;   // кг / м3 - плотность воды(для простоты Stefan eq берет плотность фазы фронта)
    const double C_L = 4'200.0;     // Дж / (кг * К) - удельная теплоемкость воды
    const double ALPHA_L = sqrt(K_L / (RHO_L * C_L)); // м / с ^ 0.5
    const double DBL_ALPHA_L = 2 * ALPHA_L;

    // Скрытая теплота плавления и температуры
    const double L = 334'000.0;     // Дж / кг
    const double T_0 = -2.0;       // град.C(температура на стенке)
    const double T_M = 0.0;        // град.C(температура плавления)
    const double T_INF = 20.0;      // град.C(температура воды вдали)
    const double RHO = RHO_S;      // плотность твердой фазы(выделяющей / поглощающей теплоту)
    const double F_SPEED = 5.7750988819576507e-05;
    const double TIME_ADD = 1 / (4 * F_SPEED * F_SPEED);

    const double DIV_S = F_SPEED / ALPHA_S;
    const double DIV_L = F_SPEED / ALPHA_L;

    const double A_S = (T_M - T_0) / erf(DIV_S);
    const double A_L = (T_M - T_INF) / erfc(DIV_L);

    const double DS = A_S / (ALPHA_S * sqrt(M_PI)) * exp(-(DIV_S * DIV_S)) * 2.0 * F_SPEED;
    const double DL = -A_L / (ALPHA_L * sqrt(M_PI)) * exp(-(DIV_L * DIV_L)) * 2.0 * F_SPEED;

    template<MaterialPhase::State state>
    inline double analyticalSolution(const Coordinates& point, double t)
    {
        return 0;
    }


    template<>
    inline double analyticalSolution<MaterialPhase::SOLID>(const Coordinates& point, double t)
    {
        //return point.x;
        //return point.x * point.x;
        return T_0 + A_S * erf(point.x / (DBL_ALPHA_S * sqrt(TIME_ADD + t)));
    }

    template<>
    inline double analyticalSolution<MaterialPhase::LIQUID>(const Coordinates& point, double t)
    {
        //return point.x;
        //return point.x * point.x;
        return T_INF + A_L * erfc(point.x / (DBL_ALPHA_L * sqrt(TIME_ADD + t)));
    }

    inline double analyticalFrontPosition(double t)
    {
        return 2 * F_SPEED * sqrt(TIME_ADD + t);
    }

    template<MaterialPhase::State>
    inline double initialCondition(const Coordinates& point)
    {
        return 0.0;
    }

    template<>
    inline double initialCondition<MaterialPhase::SOLID>(const Coordinates& point)
    {
        //return point.x * point.x;
        return T_0 + A_S * erf(DIV_S * point.x);
        //return 271.15 + point.x * 2;
        //return point.x;
        //return 0.0;
    }

    template<>
    inline double initialCondition<MaterialPhase::LIQUID>(const Coordinates& point)
    {
        //return point.x * point.x;
        return T_INF + A_L * erfc(DIV_L * point.x);
        //return 293.15 - (2 - point.x)*20;
        //return 273.15 + (point.x - 1) * 20;
        //return point.x;
        //return 0.0;
    }


    template<MaterialPhase::State>
    inline void initialConditionGradient(const Coordinates& point, Coordinates& gradient)
    {
        return  gradient = { 0, 0, 0 };;
    }

    template<>
    inline void initialConditionGradient<MaterialPhase::SOLID>(const Coordinates& point, Coordinates& gradient)
    {
        //gradient = { -2, 0, 0 };
        gradient = { DS, 0, 0 };
    }

    template<>
    inline void initialConditionGradient<MaterialPhase::LIQUID>(const Coordinates& point, Coordinates& gradient)
    {
        //gradient = { -20, 0, 0 };
        gradient = { DL, 0, 0 };
    }

//#define POWER_FUNCTION
#ifdef POWER_FUNCTION
    inline double powerFunction(const Coordinates& point)
    {
        //return 293.15 - (point.x + 1)*20;
        //return 0;
        //return point.x;
        return -2;
    }
#endif
}
