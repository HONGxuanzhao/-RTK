#pragma once
#ifndef SATELLITE_CALCULATIONS_H
#define SATELLITE_CALCULATIONS_H

#include "DECODE.h"
#include <string>

/**
 * @brief 计算GPS卫星位置
 * @param eph GPS星历
 * @param reception_sow 接收时刻（GPS时）
 * @param pseudo_range 伪距观测值（用于信号传播时间计算）
 * @return SatPosition 卫星位置和钟差
 */
SatPosition calculate_gps_position(const Ephemeris& eph, double reception_sow, double pseudo_range);

/**
 * @brief 计算BDS卫星位置
 * @param eph BDS星历
 * @param reception_sow 接收时刻（GPS时）
 * @param pseudo_range 伪距观测值
 * @return SatPosition 卫星位置和钟差
 */
SatPosition calculate_bds_position(const Ephemeris& eph, double reception_sow, double pseudo_range);

/**
 * @brief GPS时间转换为UTC时间字符串
 * @param week GPS周
 * @param secondsOfWeek 周内秒
 * @return std::string UTC时间字符串 (YYYY-MM-DD HH:MM:SS.sss)
 */
std::string gpsTimeToUTC(int week, double secondsOfWeek);

#endif