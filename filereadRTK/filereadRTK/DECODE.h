#pragma once
#ifndef DECODE_H
#define DECODE_H

#include <string>
#include <vector>
#include <cstdint>
#include <iostream>
#include <map>
#include <fstream>
#include "gnss_type.h"
#include "SPP.h"
#include "RTK.h"

/**
 * @brief NovAtel OEM7二进制日志解码器 & RINEX 解码器
 */
class Oem7Decoder
{
public:
    Oem7Decoder(const std::string& rover_filename);
    // [DECODE.h] 在 public 区域添加
    static bool readRinexHeaderCoords(const std::string& filename, double* xyz);
    // --- 二进制处理接口 ---
    void processLogFile();
    void loadBaseStationLog(const std::string& base_filename);

    // --- RINEX 处理接口 ---
    void processRinexData(const std::string& rover_obs_file,
        const std::string& nav_file,
        const std::string& base_obs_file = "");

    void setBaseStationCoords(double x, double y, double z);
    void setReferenceCoordinates(double x, double y, double z);
    void setOutputFile(const std::string& filename);

private:
    // --- OEM7 二进制私有方法 ---
    bool parseHeader(std::istream& file, Oem7Header& header);
    void parseRange(const std::vector<uint8_t>& buffer, uint16_t week, uint32_t msOfWeek);
    void parseGpsEphem(const std::vector<uint8_t>& buffer);
    void parseBdsEphem(const std::vector<uint8_t>& buffer);
    void parseBestPos(const std::vector<uint8_t>& buffer);
    EpochObservation parseRangeMessage(const std::vector<uint8_t>& buffer, uint16_t week, uint32_t msOfWeek);
    SatPosition calculateGpsSatPosition(int prn, double reception_sow, double pseudo_range);
    SatPosition calculateBdsSatPosition(int prn, double reception_sow, double pseudo_range);
    uint32_t calculateBlockCRC32(const std::vector<uint8_t>& buffer);
    void printSummary();

    // --- RINEX 私有方法 (核心改进) ---
    void parseRinexNav(const std::string& filename);

    // 统一的观测值文件解析函数（内部支持 V2 和 V3）
    void parseRinexObsFile(const std::string& filename, std::map<double, EpochObservation>& obs_storage, bool is_rover);

    // 辅助：处理单个解算历元
    void processEpochSolution(const EpochObservation& epoch_obs);

    // 辅助：信号类型映射
    void mapRinexSignalType(double ver, const std::string& sys, const std::vector<std::string>& types, std::map<int, SignalType>& type_map);

    // --- 成员变量 ---
    std::string roverLogFilename;
    std::string outputFilename;
    Oem7Header currentHeader;
    ProcessStats stats;

    std::map<int, Ephemeris> gps_ephemeris;
    std::map<int, Ephemeris> bds_ephemeris;

    PositionSolution current_solution;
    ReferencePosition reference_position;
    bool is_spp_initialized = false;

    bool base_log_loaded = false;
    double base_station_xyz[3] = { 0.0, 0.0, 0.0 };

    double reference_xyz[3] = { 0.0, 0.0, 0.0 };
    bool use_custom_reference = false;

    // 存储基站观测值
    std::map<double, EpochObservation> base_observations;

    static const uint32_t CRC32_POLYNOMIAL = 0xEDB88320L;
};
#endif