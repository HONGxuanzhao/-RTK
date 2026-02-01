#include "DECODE.h"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstring>
#include <set>
#include <utility>
#include "satpos.h"

// --- MODIFIED ---
// 临时结构体，用于诊断输出，增加了残差字段
struct SatelliteOutputData {
    int prn;
    std::string system;
    double p_if;
    SatPosition position;
    double residual; // 新增：用于存储伪距残差
};

// --- MODIFIED CONSTRUCTOR ---
// 在构造函数中直接初始化SPP的起始位置为(0,0,0)
Oem7Decoder::Oem7Decoder(const std::string& filename) : logFilename(filename) {
    // 强制将SPP迭代的初始位置设置为地球中心(0,0,0)
    current_solution.x = 0.0;
    current_solution.y = 0.0;
    current_solution.z = 0.0;
    current_solution.clk_gps = 0.0;
    current_solution.clk_bds = 0.0;

    // 将初始化标志位置为true，使得程序可以从第一个RANGE消息开始就进行SPP计算
    is_spp_initialized = true;
    std::cout << "[Info] SPP 初始位置已强制设置为 (0, 0, 0)。" << std::endl;
}

void Oem7Decoder::processLogFile() {
    std::ifstream file(logFilename, std::ios::binary);
    if (!file) {
        std::cerr << "错误: 无法打开文件 " << logFilename << std::endl;
        return;
    }

    while (file) {
        if (parseHeader(file, currentHeader)) {
            stats.messagesFound++;
            stats.messageCounts[currentHeader.messageId]++;

            std::vector<uint8_t> messageBuffer(currentHeader.messageLength);
            file.read(reinterpret_cast<char*>(messageBuffer.data()), currentHeader.messageLength);

            uint32_t received_crc;
            file.read(reinterpret_cast<char*>(&received_crc), sizeof(received_crc));
            if (!file) break;

            std::vector<uint8_t> crc_buffer(currentHeader.headerLength + currentHeader.messageLength);
            memcpy(crc_buffer.data(), &currentHeader, currentHeader.headerLength);
            memcpy(crc_buffer.data() + currentHeader.headerLength, messageBuffer.data(), currentHeader.messageLength);

            uint32_t calculated_crc = calculateBlockCRC32(crc_buffer);

            if (calculated_crc == received_crc) {
                stats.crcSuccess++;
                switch (currentHeader.messageId) {
                case 43:
                    parseRange(messageBuffer, currentHeader.week, currentHeader.msOfWeek);
                    break;
                case 7:
                    parseGpsEphem(messageBuffer);
                    break;
                case 1696:
                    parseBdsEphem(messageBuffer);
                    break;
                case 42:
                    parseBestPos(messageBuffer);
                    break;
                }
            }
            else {
                stats.crcFail++;
            }
        }
    }
    printSummary();
}

bool Oem7Decoder::parseHeader(std::istream& file, Oem7Header& header) {
    uint8_t sync;
    while (file.read(reinterpret_cast<char*>(&sync), 1)) {
        if (sync == 0xAA) {
            file.read(reinterpret_cast<char*>(&sync), 1);
            if (sync == 0x44) {
                file.read(reinterpret_cast<char*>(&sync), 1);
                if (sync == 0x12) {
                    file.seekg(-3, std::ios::cur);
                    file.read(reinterpret_cast<char*>(&header), sizeof(Oem7Header));
                    if (header.headerLength == sizeof(Oem7Header)) {
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

SignalType getSignalTypeFromChanStatus(uint32_t status) {
    uint32_t signal = (status >> 21) & 0x1F;
    uint32_t system = (status >> 16) & 0x7;
    if (system == 0) { // GPS
        switch (signal) {
        case 0: return SignalType::GPS_L1;
        case 17: return SignalType::GPS_L2;
        }
    }
    else if (system == 4) { // BDS
        switch (signal) {
        case 0: return SignalType::BDS_B1;
        case 2: return SignalType::BDS_B2;
        }
    }
    return SignalType::UNKNOWN;
}


// --- MODIFIED FUNCTION ---
// 主要修改此函数以生成新的诊断输出表格
void Oem7Decoder::parseRange(const std::vector<uint8_t>& buffer, uint16_t week, uint32_t msOfWeek) {
    if (!is_spp_initialized) {
        return;
    }

    uint32_t numObs;
    memcpy(&numObs, buffer.data(), sizeof(numObs));
    if (numObs == 0) return;

    std::map<std::pair<std::string, int>, SatelliteObservation> epoch_sat_data;
    const int single_obs_size = 44;
    for (uint32_t i = 0; i < numObs; ++i) {
        RangeObservation obs{};
        const uint8_t* p = buffer.data() + 4 + i * single_obs_size;
        memcpy(&obs.prn, p + 0, sizeof(obs.prn));
        memcpy(&obs.glofreq, p + 2, sizeof(obs.glofreq));
        memcpy(&obs.pseudorange, p + 4, sizeof(obs.pseudorange));
        memcpy(&obs.psrStdDev, p + 12, sizeof(obs.psrStdDev));
        memcpy(&obs.adr, p + 16, sizeof(obs.adr));
        memcpy(&obs.adrStdDev, p + 24, sizeof(obs.adrStdDev));
        memcpy(&obs.doppler, p + 28, sizeof(obs.doppler));
        memcpy(&obs.cno, p + 32, sizeof(obs.cno));
        memcpy(&obs.lockTime, p + 36, sizeof(obs.lockTime));
        memcpy(&obs.chanTrackStatus, p + 40, sizeof(obs.chanTrackStatus));

        std::string system = getSystemFromChanStatus(obs.chanTrackStatus);
        if (system != "GPS" && system != "BDS") continue;
        SignalType signal = getSignalTypeFromChanStatus(obs.chanTrackStatus);
        if (signal == SignalType::UNKNOWN) continue;

        std::pair<std::string, int> sat_key = { system, (int)obs.prn };
        epoch_sat_data[sat_key].prn = (int)obs.prn;
        epoch_sat_data[sat_key].system = system;
        epoch_sat_data[sat_key].pseudoranges[signal] = obs.pseudorange;
        epoch_sat_data[sat_key].dopplers[signal] = obs.doppler;
    }

    EpochObservation current_epoch_obs;
    current_epoch_obs.week = week;
    double reception_sow = msOfWeek / 1000.0;
    current_epoch_obs.sow = reception_sow;

    // 创建一个临时向量来存储所有用于诊断输出的数据
    std::vector<SatelliteOutputData> satellite_output_group;

    for (auto const& pair : epoch_sat_data) {
        const SatelliteObservation& val = pair.second;
        bool has_dual_freq = (val.system == "GPS" && val.pseudoranges.count(SignalType::GPS_L1) && val.pseudoranges.count(SignalType::GPS_L2)) ||
            (val.system == "BDS" && val.pseudoranges.count(SignalType::BDS_B1) && val.pseudoranges.count(SignalType::BDS_B2));

        if (has_dual_freq) {
            double p_if = 0.0;
            if (val.system == "GPS") {
                double f1_sq = FREQ_GPS_L1 * FREQ_GPS_L1;
                double f2_sq = FREQ_GPS_L2 * FREQ_GPS_L2;
                p_if = (f1_sq * val.pseudoranges.at(SignalType::GPS_L1) - f2_sq * val.pseudoranges.at(SignalType::GPS_L2)) / (f1_sq - f2_sq);
            }
            else { // BDS
                double f1_sq = FREQ_BDS_B1 * FREQ_BDS_B1;
                double f2_sq = FREQ_BDS_B2 * FREQ_BDS_B2;
                p_if = (f1_sq * val.pseudoranges.at(SignalType::BDS_B1) - f2_sq * val.pseudoranges.at(SignalType::BDS_B2)) / (f1_sq - f2_sq);
            }

            SatPosition sat_pos = (val.system == "GPS") ?
                calculateGpsSatPosition(val.prn, reception_sow, p_if) :
                calculateBdsSatPosition(val.prn, reception_sow, p_if);

            if (sat_pos.is_valid) {
                // 计算初始残差 (w = P - (rho + c*dtr - c*dts))
                double dx = sat_pos.x - current_solution.x;
                double dy = sat_pos.y - current_solution.y;
                double dz = sat_pos.z - current_solution.z;
                double geom_dist = sqrt(dx * dx + dy * dy + dz * dz);

                double receiver_clock_correction_m = (val.system == "GPS") ? current_solution.clk_gps : (current_solution.clk_gps + current_solution.clk_bds);

                double residual = p_if - (geom_dist - C_LIGHT * sat_pos.clock_bias) - receiver_clock_correction_m;

                current_epoch_obs.satellites.push_back(val);
                satellite_output_group.push_back({ val.prn, val.system, p_if, sat_pos, residual });
            }
        }
    }

    // 如果有有效的卫星，则打印诊断信息表格
    if (!satellite_output_group.empty()) {
        std::string utc_time_str = gpsTimeToUTC(week, reception_sow);
        std::cout << "\n\n[========= DIAGNOSTIC MODE: " << utc_time_str << " (Reception Time) =========]\n";
        std::cout << "[Debug] PRE-SPP CHECK: " << satellite_output_group.size() << " valid satellites will be passed to the solver.\n";

        // 打印新的表格标题
        std::cout << "------------------------------------------------------------------------------------------------------------------------------------------------------\n";
        std::cout << std::left
            << std::setw(5) << "PRN"
            << std::setw(7) << "System"
            << std::setw(18) << "IFLC Pseudo (m)"
            << std::setw(18) << "Sat X (m)"
            << std::setw(18) << "Sat Y (m)"
            << std::setw(18) << "Sat Z (m)"
            << std::setw(10) << "Sat_Week"
            << std::setw(15) << "Sat_SOW (tx)"
            << std::setw(15) << "Sat Clk (m)"

            << "\n";
        std::cout << "------------------------------------------------------------------------------------------------------------------------------------------------------\n";

        // 循环打印每颗卫星的数据
        for (const auto& data : satellite_output_group) {
            std::cout << std::left << std::setw(5) << data.prn
                << std::setw(7) << data.system
                << std::fixed << std::setprecision(3)
                << std::setw(18) << data.p_if
                << std::setw(18) << data.position.x
                << std::setw(18) << data.position.y
                << std::setw(18) << data.position.z
                << std::setw(10) << week
                << std::fixed << std::setprecision(4) << std::setw(15) << data.position.transmission_sow
                << std::fixed << std::setprecision(3) << std::setw(15) << data.position.clock_bias * C_LIGHT // 钟差转换为米

                << "\n";
        }
        std::cout << "------------------------------------------------------------------------------------------------------------------------------------------------------\n";
    }

    // 调用SPP函数进行定位和测速
    if (current_epoch_obs.satellites.size() >= 4) {
        if (perform_spp(current_epoch_obs, gps_ephemeris, bds_ephemeris, current_solution)) {
            stats.obsCalculated++;
            std::string utc_time_str = gpsTimeToUTC(current_solution.week, current_solution.sow);
            std::cout << "\n--- SPP Solution at " << utc_time_str << " ---\n";
            std::cout << "SPP 成功: 参与解算的卫星数 = " << current_solution.num_sats << ", PDOP = " << std::fixed << std::setprecision(4) << current_solution.pdop << "\n";
            std::cout << " -> 计算坐标 ECEF (m): X=" << current_solution.x << ", Y=" << current_solution.y << ", Z=" << current_solution.z << "\n";
            std::cout << " -> 计算速度 ECEF (m/s): Vx=" << current_solution.vx << ", Vy=" << current_solution.vy << ", Vz=" << current_solution.vz << "\n";

            if (reference_position.is_available) {
                std::cout << " -> 参考坐标 ECEF (m): X=" << reference_position.xyz[0] << ", Y=" << reference_position.xyz[1] << ", Z=" << reference_position.xyz[2] << "\n";
                ENUError enu_err = calculate_enu_error(reference_position, current_solution);
                std::cout << " -> 定位误差 (m):\n";
                std::cout << "      - dX=" << (current_solution.x - reference_position.xyz[0]) << ", dY=" << (current_solution.y - reference_position.xyz[1]) << ", dZ=" << (current_solution.z - reference_position.xyz[2]) << "\n";
                std::cout << "      - dE=" << enu_err.e << ", dN=" << enu_err.n << ", dU=" << enu_err.u << " (东-北-天)\n";
            }
        }
    }
}


void Oem7Decoder::parseGpsEphem(const std::vector<uint8_t>& buffer) {
    // 检查buffer大小，确保至少包含所有需要的字段直到af2
    if (buffer.size() < 204) return;
    const uint8_t* p = buffer.data();
    Ephemeris eph = {};
    uint32_t prn_32; memcpy(&prn_32, p, 4); eph.prn = prn_32;
    if (eph.prn == 0) return;

    // 根据手册第333页 "Log 7 GPSEPHEM" 的偏移量进行修正
    uint32_t health_32; memcpy(&health_32, p + 12, 4); eph.sv_health = health_32;
    uint32_t iode1_32, iode2_32;
    memcpy(&iode1_32, p + 16, 4); // IODE1 in doc, corresponds to IODC
    memcpy(&iode2_32, p + 20, 4); // IODE2 in doc, corresponds to IODE
    eph.iodc = iode1_32;
    eph.iode = iode2_32;
    uint32_t week_32;
    memcpy(&week_32, p + 24, 4);
    eph.week = week_32;
    memcpy(&eph.toe, p + 32, 8);
    memcpy(&eph.sqrtA, p + 40, 8);
    memcpy(&eph.delta_n, p + 48, 8);
    memcpy(&eph.M0, p + 56, 8);
    memcpy(&eph.e, p + 64, 8);
    memcpy(&eph.omega, p + 72, 8);
    memcpy(&eph.cuc, p + 80, 8);
    memcpy(&eph.cus, p + 88, 8);
    memcpy(&eph.crc, p + 96, 8);
    memcpy(&eph.crs, p + 104, 8);
    memcpy(&eph.cic, p + 112, 8);
    memcpy(&eph.cis, p + 120, 8);
    memcpy(&eph.i0, p + 128, 8);
    memcpy(&eph.iDot, p + 136, 8);
    memcpy(&eph.OMEGA0, p + 144, 8);
    memcpy(&eph.OMEGADot, p + 152, 8);
    memcpy(&eph.toc, p + 164, 8);
    memcpy(&eph.tgd, p + 172, 8);
    memcpy(&eph.af0, p + 180, 8);
    memcpy(&eph.af1, p + 188, 8);
    memcpy(&eph.af2, p + 196, 8);

    gps_ephemeris[eph.prn] = eph;
    stats.gpsEphemerisStored = gps_ephemeris.size();
}
void Oem7Decoder::parseBdsEphem(const std::vector<uint8_t>& buffer)
{
    if (buffer.size() < 196) return;
    const uint8_t* p = buffer.data();
    Ephemeris eph = {};
    uint32_t prn_32; memcpy(&prn_32, p, 4); eph.prn = prn_32;
    if (eph.prn == 0) return;
    uint32_t week_32, svh_32, aodc_32, aode_32;
    memcpy(&week_32, p + 4, 4); eph.week = week_32;
    memcpy(&svh_32, p + 16, 4); eph.sv_health = svh_32 & 1;
    memcpy(&eph.tgd1, p + 20, 8);
    memcpy(&eph.tgd2, p + 28, 8);
    memcpy(&aodc_32, p + 36, 4); eph.iodc = aodc_32; // AODC
    uint32_t toc_32;
    memcpy(&toc_32, p + 40, 4);
    eph.toc = static_cast<double>(toc_32);
    memcpy(&eph.af0, p + 44, 8);
    memcpy(&eph.af1, p + 52, 8);
    memcpy(&eph.af2, p + 60, 8);
    memcpy(&aode_32, p + 68, 4); eph.iode = aode_32; // AODE
    uint32_t toe_32;
    memcpy(&toe_32, p + 72, 4);
    eph.toe = static_cast<double>(toe_32);
    memcpy(&eph.sqrtA, p + 76, 8);
    memcpy(&eph.e, p + 84, 8);
    memcpy(&eph.omega, p + 92, 8);
    memcpy(&eph.delta_n, p + 100, 8);
    memcpy(&eph.M0, p + 108, 8);
    memcpy(&eph.OMEGA0, p + 116, 8);
    memcpy(&eph.OMEGADot, p + 124, 8);
    memcpy(&eph.i0, p + 132, 8);
    memcpy(&eph.iDot, p + 140, 8);
    memcpy(&eph.cuc, p + 148, 8);
    memcpy(&eph.cus, p + 156, 8);
    memcpy(&eph.crc, p + 164, 8);
    memcpy(&eph.crs, p + 172, 8);
    memcpy(&eph.cic, p + 180, 8);
    memcpy(&eph.cis, p + 188, 8);

    bds_ephemeris[eph.prn] = eph;
    stats.bdsEphemerisStored = bds_ephemeris.size();
}

// --- MODIFIED FUNCTION ---
// 此函数现在只负责设置参考位置，不再初始化SPP
void Oem7Decoder::parseBestPos(const std::vector<uint8_t>& buffer) {
    if (buffer.size() < 32) return;
    const uint8_t* p = buffer.data();

    double lat_deg, lon_deg, hgt;
    memcpy(&lat_deg, p + 8, 8);
    memcpy(&lon_deg, p + 16, 8);
    memcpy(&hgt, p + 24, 8);

    if (fabs(lat_deg) > 90 || fabs(lon_deg) > 180) {
        return;
    }

    double lat_rad = lat_deg * PI / 180.0;
    double lon_rad = lon_deg * PI / 180.0;

    // 仅当参考位置未设置时，才从BESTPOS消息中获取并设置
    if (!reference_position.is_available) {
        pos2ecef(lat_rad, lon_rad, hgt, reference_position.xyz);
        reference_position.blh[0] = lat_rad;
        reference_position.blh[1] = lon_rad;
        reference_position.blh[2] = hgt;
        reference_position.is_available = true;
        std::cout << "[Info] 已从 BESTPOS 设置参考位置。" << std::endl;
    }
}

SatPosition Oem7Decoder::calculateGpsSatPosition(int prn, double reception_sow, double pseudo_range) {
    auto it = gps_ephemeris.find(prn);
    if (it == gps_ephemeris.end()) return { 0, 0, 0, 0, 0, 0, 0, 0, false };
    return calculate_gps_position(it->second, reception_sow, pseudo_range);
}

SatPosition Oem7Decoder::calculateBdsSatPosition(int prn, double reception_sow, double pseudo_range) {
    auto it = bds_ephemeris.find(prn);
    if (it == bds_ephemeris.end()) return { 0, 0, 0, 0, 0, 0, 0, 0, false };
    return calculate_bds_position(it->second, reception_sow, pseudo_range);
}

std::string Oem7Decoder::getSystemFromChanStatus(uint32_t status) {
    uint32_t system = (status >> 16) & 0x7;
    switch (system) {
    case 0: return "GPS";
    case 4: return "BDS";
    default: return "UNK";
    }
}

uint32_t Oem7Decoder::calculateBlockCRC32(const std::vector<uint8_t>& buffer) {
    uint32_t crc = 0;
    for (uint8_t byte : buffer) {
        crc ^= byte;
        for (int j = 0; j < 8; j++) {
            if (crc & 1) crc = (crc >> 1) ^ CRC32_POLYNOMIAL;
            else crc >>= 1;
        }
    }
    return crc;
}

void Oem7Decoder::printSummary() {
    std::cout << "\n--- 处理摘要 ---\n";
    std::cout << "总读取字节:       " << stats.totalBytesRead << "\n";
    std::cout << "找到的消息总数:         " << stats.messagesFound << "\n";
    std::cout << "CRC 成功/失败:       " << stats.crcSuccess << " / " << stats.crcFail << "\n";
    std::cout << "SPP解算成功次数: " << stats.obsCalculated << "\n";
    std::cout << "GPS 星历数:   " << stats.gpsEphemerisStored << "\n";
    std::cout << "BDS 星历数:   " << stats.bdsEphemerisStored << "\n";
    std::cout << "--------------------------\n";
}