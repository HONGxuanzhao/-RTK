// gnss_types.h
#pragma once
#ifndef GNSS_TYPES_H
#define GNSS_TYPES_H

#include <string>
#include <vector>
#include <cstdint>
#include <map>

// ==========================================================
//               物理和数学常量
// ==========================================================
#define PI 3.1415926535898
#define C_LIGHT 299792458.0
#define SECPERWEEK 604800.0
#define GPST_BDT_LEAP 14.0
#define GM_GPS 3.986005e14
#define OMEGA_GPS 7.2921151467e-5
#define GM_BDS 3.986004418e14
#define OMEGA_BDS 7.2921150e-5
#define F_RELATIVITY -4.442807633e-10
#define WGS84_A 6378137.0
#define WGS84_F  (1.0/298.257223563)
#define WGS84_E2 (WGS84_F * (2.0 - WGS84_F))
const double FREQ_GPS_L1 = 1575.42e6;  // Hz
const double FREQ_GPS_L2 = 1227.60e6;  // Hz
const double FREQ_BDS_B1 = 1561.098e6; // Hz
const double FREQ_BDS_B2 = 1207.14e6;  // Hz
#pragma pack(push, 1)

// ==========================================================
//                       核心数据结构
// ==========================================================
enum class SignalType {
    UNKNOWN,
    GPS_L1,
    GPS_L2,
    BDS_B1,
    BDS_B2
};

struct Ephemeris {
    int prn, week, sv_health, iode, iodc;
    double toe, toc, sqrtA, e, i0, iDot, omega, OMEGA0, OMEGADot, M0, delta_n;
    double cuc, cus, crc, crs, cic, cis;
    double af0, af1, af2;
    double tgd, tgd1, tgd2;
};

struct Oem7Header {
    uint8_t sync1, sync2, sync3, headerLength;
    uint16_t messageId;
    uint8_t messageType, portAddress;
    uint16_t messageLength, sequence;
    uint8_t idleTime, timeStatus;
    uint16_t week;
    uint32_t msOfWeek;
    uint32_t receiverStatus;
    uint16_t reserved, receiverSwVersion;
};

struct RangeObservation {
    uint16_t prn, glofreq;
    uint32_t chanTrackStatus;
    double pseudorange;
    float psrStdDev;
    double adr;
    float adrStdDev;
    float doppler;
    float cno;
    float lockTime;
};

// --- MODIFIED ---
// 添加了卫星速度(vx, vy, vz)和钟速(clock_drift)
struct SatPosition {
    double x, y, z, clock_bias;
    double vx, vy, vz, clock_drift; // 新增：卫星速度和钟速
    double transmission_sow;
    bool is_valid;
};

struct ProcessStats {
    long long totalBytesRead = 0, messagesFound = 0, crcSuccess = 0, crcFail = 0, obsCalculated = 0;
    int gpsEphemerisStored = 0, bdsEphemerisStored = 0;
    std::map<int, int> messageCounts;
};

// --- MODIFIED ---
// 添加了多普勒观测值的存储
struct SatelliteObservation {
    int prn;
    std::string system;
    std::map<SignalType, double> pseudoranges;
    std::map<SignalType, double> dopplers; // 新增：存储多普勒值
};

struct EpochObservation {
    int week;
    double sow;
    std::vector<SatelliteObservation> satellites;
};

// --- MODIFIED ---
// 添加了接收机速度(vx, vy, vz)和钟速(clock_drift)
struct PositionSolution {
    int week;
    double sow;
    double x = 0.0, y = 0.0, z = 0.0;
    double vx = 0.0, vy = 0.0, vz = 0.0;     // 新增：接收机速度
    double clk_gps = 0.0, clk_bds = 0.0;
    double clock_drift = 0.0;               // 新增：接收机钟速
    int num_sats = 0;
    double pdop = 0.0;
};

struct ReferencePosition {
    double xyz[3] = { 0.0, 0.0, 0.0 };
    double blh[3] = { 0.0, 0.0, 0.0 };
    bool is_available = false;
};

struct ENUError { double e = 0.0, n = 0.0, u = 0.0; };

#pragma pack(pop)

#endif // GNSS_TYPES_H