#pragma once
#ifndef SATELLITE_CALCULATIONS_H
#define SATELLITE_CALCULATIONS_H

#include "DECODE.h"
#include <string>
#include <vector>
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
/**
 * @brief 矩阵求逆 (高斯-约旦消元法)
 * @param n 矩阵维数 (n x n)
 * @param a 输入矩阵 (一维数组表示，行优先)
 * @param inv_a 输出逆矩阵
 * @return 0: 成功, -1: 奇异矩阵
 */
int matrix_inv(int n, const double* a, double* inv_a);
/**
 * @brief 矩阵转置
 * @param m 行数
 * @param n 列数
 * @param a 输入矩阵 (m x n)
 * @param at 输出转置矩阵 (n x m)
 */
void matrix_transpose(int m, int n, const double* a, double* at);

/**
 * @brief 矩阵乘法 (C = A * B)
 * @param m A的行数
 * @param n A的列数 (也是B的行数)
 * @param p B的列数
 * @param a 输入矩阵A (m x n)
 * @param b 输入矩阵B (n x p)
 * @param c 输出矩阵C (m x p)
 */
void matrix_multiply(int m, int n, int p, const double* a, const double* b, double* c);
#endif