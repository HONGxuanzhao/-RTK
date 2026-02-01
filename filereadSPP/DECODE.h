#pragma once
#ifndef DECODE_H
#define DECODE_H
#include <string>
#include <vector>
#include <cstdint>
#include <iostream>
#include <map>
#include "gnss_type.h"
#include "SPP.h"
// 解码器类
class Oem7Decoder 
{
public:
    Oem7Decoder(const std::string& filename);
    void processLogFile();
private:
    // 解析函数
    bool parseHeader(std::istream& file, Oem7Header& header);
    void parseRange(const std::vector<uint8_t>& buffer, uint16_t week, uint32_t msOfWeek);
    void parseGpsEphem(const std::vector<uint8_t>& buffer);
    void parseBdsEphem(const std::vector<uint8_t>& buffer);
    void parseBestPos(const std::vector<uint8_t>& buffer);
    // 卫星位置计算
    SatPosition calculateGpsSatPosition(int prn, double reception_sow, double pseudo_range);
    SatPosition calculateBdsSatPosition(int prn, double reception_sow, double pseudo_range);
    // 辅助函数
    std::string getSystemFromChanStatus(uint32_t status);
    uint32_t calculateBlockCRC32(const std::vector<uint8_t>& buffer);
    void printSummary();
    std::string logFilename;
    Oem7Header currentHeader;
    ProcessStats stats;
    // 存储星历数据
    std::map<int, Ephemeris> gps_ephemeris;
    std::map<int, Ephemeris> bds_ephemeris;
    // 存储SPP解和参考位置
    PositionSolution current_solution;
    ReferencePosition reference_position;
    // === 新增：SPP初始化状态标志 ===
    bool is_spp_initialized = false;
    static const uint32_t CRC32_POLYNOMIAL = 0xEDB88320L;
};
#endif // DECODE_H
