// SPP.h
#pragma once
#ifndef SPP_H
#define SPP_H

#include "gnss_type.h" // 确保包含了gnss_types.h
#include <cmath>

// SPP主计算函数 (函数签名已更新)
bool perform_spp(const EpochObservation& obs_data,
    const std::map<int, Ephemeris>& gps_eph, 
    const std::map<int, Ephemeris>& bds_eph, 
    PositionSolution& solution);

// 误差计算与坐标转换函数 (保持不变)
void ecef2pos(const double* r, double* pos);
void pos2ecef(double lat, double lon, double h, double* r);
void ecef2enu(const double* pos, const double* dr, double* e);
ENUError calculate_enu_error(const ReferencePosition& ref, const PositionSolution& sol);

#endif // SPP_H