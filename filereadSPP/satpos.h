#pragma once
#ifndef SATELLITE_CALCULATIONS_H
#define SATELLITE_CALCULATIONS_H

#include "DECODE.h" // 引入我们定义的数据结构
#include <string>
/**
 * @brief 根据GPS星历计算卫星位置和时钟偏差
 * @param eph 卫星星历
 * @param reception_sow 信号接收时刻的周内秒
 * @param pseudo_range 伪距观测值
 * @return SatPosition 包含卫星位置和时钟偏差的结构体
 */
SatPosition calculate_gps_position(const Ephemeris& eph, double reception_sow, double pseudo_range);

/**
 * @brief 根据BDS星历计算卫星位置和时钟偏差
 * @param eph 卫星星历
 * @param reception_sow 信号接收时刻的周内秒
 * @param pseudo_range 伪距观测值
 * @return SatPosition 包含卫星位置和时钟偏差的结构体
 */
SatPosition calculate_bds_position(const Ephemeris& eph, double reception_sow, double pseudo_range);
std::string gpsTimeToUTC(int week, double secondsOfWeek);
#endif // SATELLITE_CALCULATIONS_H