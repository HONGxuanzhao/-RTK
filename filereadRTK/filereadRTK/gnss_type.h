#pragma once
#ifndef GNSS_TYPES_H
#define GNSS_TYPES_H

#include <string>
#include <vector>
#include <cstdint>
#include <map>

// 数学与物理常数
#define PI 3.1415926535898                // 圆周率
//#define C_LIGHT 299792458.0               // 光速 (m/s)
#define C_LIGHT 299792458.0 
#define SECPERWEEK 604800.0               // 一周的秒数
#define GPST_BDT_LEAP 14.0                // GPS与北斗时 leap seconds差
#define GM_GPS 3.986005e14                // 地球引力常数 (GPS, m³/s²)
#define OMEGA_GPS 7.2921151467e-5         // 地球自转角速度 (GPS, rad/s)
#define GM_BDS 3.986004418e14             // 地球引力常数 (BDS, m³/s²)
#define OMEGA_BDS 7.2921150e-5            // 地球自转角速度 (BDS, rad/s)
#define F_RELATIVITY -4.442807633e-10     // 相对论校正系数
#define WGS84_A 6378137.0                 // WGS84椭球长半轴 (m)
#define WGS84_F  (1.0/298.257223563)      // WGS84椭球扁率
#define WGS84_E2 (WGS84_F * (2.0 - WGS84_F))  // WGS84第一偏心率平方

// 信号频率
const double FREQ_GPS_L1 = 1575.42e6;   // GPS L1 (Hz)
const double FREQ_GPS_L2 = 1227.60e6;   // GPS L2 (Hz)
const double FREQ_BDS_B1 = 1561.098e6;  // BDS B1I
const double FREQ_BDS_B2 = 1207.140e6;  // BDS B2I (1207.14 MHz) - 恢复为标准B2I
const double FREQ_BDS_B3 = 1268.520e6;  // BDS B3I (1268.52 MHz) - 新增
#pragma pack(push, 1)  // 结构体按1字节对齐

/**
 * @brief 信号类型枚举
 */
enum class SignalType {
    UNKNOWN,
    GPS_L1,
    GPS_L2,
    BDS_B1,
    BDS_B2,
    BDS_B3 // [新增]
};
/**
 * @brief 星历数据结构
 *
 * 包含开普勒轨道参数和钟差参数
 */
struct Ephemeris {
    int prn, week, sv_health, iode, iodc;  // 卫星PRN、周、健康状态、星历数据期号
    double toe, toc;                        // 星历参考时刻、钟差参考时刻
    double sqrtA, e, i0, iDot, omega, OMEGA0, OMEGADot, M0, delta_n;  // 轨道根数
    double cuc, cus, crc, crs, cic, cis;    // 调和校正系数
    double af0, af1, af2;                   // 钟差多项式系数
    double tgd, tgd1, tgd2;                 // 群延迟参数
};

/**
 * @brief OEM7消息头结构
 *
 * 字节布局：
 * - 同步码: 0xAA 0x44 0x12
 * - 消息ID: 43(RANGE), 7(GPS星历), 1696(BDS星历)等
 */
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

/**
 * @brief 单个观测量结构
 */
struct RangeObservation {
    uint16_t prn;
    uint16_t glofreq;
    double pseudorange;   // 伪距 (m)
    float psrStdDev;
    double adr;           // 载波相位 (cycles)
    float adrStdDev;
    float doppler;        // 多普勒 (Hz)
    float cno;            // 载噪比 (dB-Hz)
    float lockTime;
    uint32_t chanTrackStatus;  // 通道跟踪状态
};

/**
 * @brief 卫星位置和钟差
 */
struct SatPosition {
    double x, y, z, clock_bias;      // 位置(m)和钟差(s)
    double vx, vy, vz, clock_drift;  // 速度(m/s)和钟漂(s/s)
    double transmission_sow;         // 信号发射时刻
    bool is_valid;                   // 数据有效性
};

/**
 * @brief 处理统计
 */
struct ProcessStats {
    long long totalBytesRead = 0, messagesFound = 0, crcSuccess = 0, crcFail = 0, obsCalculated = 0;
    int gpsEphemerisStored = 0, bdsEphemerisStored = 0;
    std::map<int, int> messageCounts;  // 消息ID计数
};

/**
 * @brief 单颗卫星观测
 */
struct SatelliteObservation {
    int prn;
    std::string system;
    std::map<SignalType, double> pseudoranges;   // 各信号伪距
    std::map<SignalType, double> carrier_phases; // 各信号载波相位
    std::map<SignalType, double> dopplers;      // 各信号多普勒
};

/**
 * @brief 历元观测
 */
struct EpochObservation {
    int week;
    double sow;  // 周内秒
    std::vector<SatelliteObservation> satellites;
};

/**
 * @brief 定位解
 */
struct PositionSolution {
    int week;
    double sow;
    double x = 0.0, y = 0.0, z = 0.0;        // ECEF位置 (m)
    double vx = 0.0, vy = 0.0, vz = 0.0;     // ECEF速度 (m/s)
    double clk_gps = 0.0, clk_bds = 0.0;     // 接收机钟差 (m)
    double clock_drift = 0.0;                // 接收机钟漂 (m/s)
    int num_sats = 0;                        // 卫星数
    double pdop = 0.0;                       // 位置精度因子
};

/**
 * @brief 参考位置
 */
struct ReferencePosition {
    double xyz[3] = { 0.0, 0.0, 0.0 };  // ECEF坐标
    double blh[3] = { 0.0, 0.0, 0.0 };  // 大地坐标
    bool is_available = false;
};

/**
 * @brief ENU误差
 */
struct ENUError {
    double e = 0.0, n = 0.0, u = 0.0;  // 东、北、天向误差 (m)
};

#pragma pack(pop)

#endif