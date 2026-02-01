#pragma once
#ifndef SPP_H
#define SPP_H

#include "gnss_type.h"
#include <cmath>

/**
 * @brief 单点定位（SPP）主函数
 */
bool perform_spp(const EpochObservation& obs_data,
    const std::map<int, Ephemeris>& gps_eph,
    const std::map<int, Ephemeris>& bds_eph,
    PositionSolution& solution);

/**
 * @brief ECEF转大地坐标
 */
void ecef2pos(const double* r, double* pos);

/**
 * @brief 大地坐标转ECEF
 */
void pos2ecef(double lat, double lon, double h, double* r);

/**
 * @brief ECEF转ENU局部坐标
 */
void ecef2enu(const double* pos, const double* dr, double* e);

/**
 * @brief 计算ENU误差
 */
ENUError calculate_enu_error(const ReferencePosition& ref, const PositionSolution& sol);

#endif