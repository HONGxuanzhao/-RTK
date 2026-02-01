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
#include <sstream>
#include "satpos.h"

// ---------------------------------------------------------
// 辅助函数区域
// ---------------------------------------------------------

static std::string getSystemFromChanStatus(uint32_t status) {
    uint32_t system = (status >> 16) & 0x7;
    switch (system) {
    case 0: return "GPS";
    case 4: return "BDS";
    default: return "UNK";
    }
}

static SignalType getSignalTypeFromChanStatus(uint32_t status) {
    uint32_t signal = (status >> 21) & 0x1F;
    uint32_t system = (status >> 16) & 0x7;

    if (system == 0) { // GPS
        switch (signal) {
        case 0: return SignalType::GPS_L1;
        case 5: return SignalType::GPS_L2;
        case 9: return SignalType::GPS_L2;
        case 17: return SignalType::GPS_L2;
        default: return SignalType::UNKNOWN;
        }
    }
    else if (system == 4) { // BDS
        switch (signal) {
        case 0: return SignalType::BDS_B1;
        case 1: return SignalType::BDS_B2;
        case 2: return SignalType::BDS_B3;
        case 4: return SignalType::BDS_B3;
        default: return SignalType::UNKNOWN;
        }
    }
    return SignalType::UNKNOWN;
}

static double str2num(const std::string& s, int i, int n) {
    if (i >= s.length()) return 0.0;
    if (i + n > s.length()) n = s.length() - i;
    std::string sub = s.substr(i, n);
    std::replace(sub.begin(), sub.end(), 'D', 'E');
    std::replace(sub.begin(), sub.end(), 'd', 'e');
    try {
        if (sub.find_first_not_of(' ') == std::string::npos) return 0.0;
        return std::stod(sub);
    }
    catch (...) { return 0.0; }
}

// ---------------------------------------------------------
// Oem7Decoder 类实现
// ---------------------------------------------------------

Oem7Decoder::Oem7Decoder(const std::string& filename) : roverLogFilename(filename) {
    current_solution.x = 0.0;
    current_solution.y = 0.0;
    current_solution.z = 0.0;
    current_solution.clk_gps = 0.0;
    current_solution.clk_bds = 0.0;
    is_spp_initialized = true;
}

void Oem7Decoder::setOutputFile(const std::string& filename) {
    outputFilename = filename;
}

void Oem7Decoder::setReferenceCoordinates(double x, double y, double z) {
    reference_xyz[0] = x;
    reference_xyz[1] = y;
    reference_xyz[2] = z;
    use_custom_reference = true;
}

void Oem7Decoder::setBaseStationCoords(double x, double y, double z) {
    base_station_xyz[0] = x;
    base_station_xyz[1] = y;
    base_station_xyz[2] = z;
}

// =========================================================
// 1. RINEX 处理核心逻辑 (支持 V2 和 V3)
// =========================================================

void Oem7Decoder::processRinexData(const std::string& rover_obs_file,
    const std::string& nav_file,
    const std::string& base_obs_file)
{
    // 1. 初始化输出文件
    if (!outputFilename.empty()) {
        std::ofstream out_file(outputFilename);
        if (out_file) {
            out_file << "Time(UTC) PDOP "
                << "SPP_X SPP_Y SPP_Z SPP_dX SPP_dY SPP_dZ SPP_3D_Err "
                << "RTK_X RTK_Y RTK_Z RTK_dX RTK_dY RTK_dZ RTK_3D_Err RTK_Status\n";
            out_file.close();
        }
    }

    // 2. 解析星历
    std::cout << "[RINEX] Loading Ephemeris from: " << nav_file << std::endl;
    parseRinexNav(nav_file);
    std::cout << "  - GPS Ephemeris count: " << gps_ephemeris.size() << std::endl;
    std::cout << "  - BDS Ephemeris count: " << bds_ephemeris.size() << std::endl;

    // 3. 解析基站观测值
    if (!base_obs_file.empty()) {
        std::cout << "[RINEX] Loading Base Obs from: " << base_obs_file << std::endl;
        parseRinexObsFile(base_obs_file, base_observations, false);
        base_log_loaded = true;
        std::cout << "  - Base Epochs loaded: " << base_observations.size() << std::endl;
    }

    // 4. 解析并处理流动站观测值
    std::cout << "[RINEX] Processing Rover Obs: " << rover_obs_file << std::endl;
    std::map<double, EpochObservation> dummy_rover_store; // 不需要存储所有流动站数据，但为了复用函数，传个空的
    parseRinexObsFile(rover_obs_file, dummy_rover_store, true);
}

/**
 * @brief 核心观测值文件解析器 (支持 V2 和 V3)
 * @param is_rover 如果为 true，则边解析边进行 SPP/RTK 处理；如果为 false，则仅存储到 obs_storage
 */
void Oem7Decoder::parseRinexObsFile(const std::string& filename,
    std::map<double, EpochObservation>& obs_storage,
    bool is_rover)
{
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "[ERROR] Cannot open obs file: " << filename << std::endl;
        return;
    }

    std::string line;
    double rinex_ver = 3.0; // 默认
    std::map<std::string, std::map<int, SignalType>> obs_types_map;

    // --- 1. Header Parsing ---
    while (std::getline(file, line)) {
        if (line.find("RINEX VERSION / TYPE") != std::string::npos) {
            try { rinex_ver = std::stod(line.substr(0, 9)); }
            catch (...) {}
            // std::cout << "  - Version: " << rinex_ver << std::endl;
        }
        else if (line.find("SYS / # / OBS TYPES") != std::string::npos) { // RINEX 3
            std::string sys = line.substr(0, 1);
            std::string types_str = line.length() > 60 ? line.substr(7, 54) : "";

            std::vector<std::string> types;
            for (size_t k = 0; k + 3 <= types_str.length(); k += 4) {
                std::string t = types_str.substr(k, 3);
                if (t != "   ") types.push_back(t);
            }
            mapRinexSignalType(rinex_ver, sys, types, obs_types_map[sys]);
        }
        else if (line.find("# / TYPES OF OBSERV") != std::string::npos) { // RINEX 2
            int num_types = std::stoi(line.substr(0, 6));
            std::vector<std::string> types;

            for (int k = 0; k < 9 && k < num_types; ++k) {
                if (10 + k * 6 + 2 <= line.length())
                    types.push_back(line.substr(10 + k * 6, 2));
            }

            int types_read = types.size();
            while (types_read < num_types && std::getline(file, line)) {
                if (line.find("# / TYPES OF OBSERV") == std::string::npos && line.length() > 60) {
                    // 某些非标准文件可能没有重复标签
                }
                for (int k = 0; k < 9 && types_read < num_types; ++k) {
                    if (10 + k * 6 + 2 <= line.length()) {
                        types.push_back(line.substr(10 + k * 6, 2));
                        types_read++;
                    }
                }
            }
            mapRinexSignalType(rinex_ver, "G", types, obs_types_map["G"]);
            mapRinexSignalType(rinex_ver, "C", types, obs_types_map["C"]);
        }
        if (line.find("END OF HEADER") != std::string::npos) break;
    }

    // --- 2. Body Parsing ---
    EpochObservation epoch_obs{};
    epoch_obs.week = 0;
    epoch_obs.sow = 0.0;
    bool epoch_valid = false;

    auto ymd2gpst = [](int y, int m, int d, int h, int n, double s, int& week) -> double {
        if (m <= 2) { y--; m += 12; }
        int J = (int)(365.25 * y) + (int)(30.6001 * (m + 1)) + d + 1720982;
        double total_days = J - 2444245 + (h * 3600 + n * 60 + s) / 86400.0;
        week = (int)(total_days / 7);
        return (total_days - week * 7) * 86400.0;
        };

    while (std::getline(file, line)) {
        if (line.empty()) continue;

        // === RINEX 3 Epoch Start ===
        if (line[0] == '>') {
            if (epoch_valid) {
                if (is_rover) processEpochSolution(epoch_obs);
                else obs_storage[epoch_obs.sow] = epoch_obs;
            }

            epoch_obs.satellites.clear();
            int year = std::stoi(line.substr(2, 4));
            int month = std::stoi(line.substr(7, 2));
            int day = std::stoi(line.substr(10, 2));
            int hour = std::stoi(line.substr(13, 2));
            int min = std::stoi(line.substr(16, 2));
            double sec = std::stod(line.substr(19, 11));
            epoch_obs.sow = ymd2gpst(year, month, day, hour, min, sec, epoch_obs.week);
            epoch_valid = true;
        }
        // === RINEX 3 Satellite Data ===
        else if (rinex_ver >= 2.99 && epoch_valid) {
            if (line.length() < 3) continue;
            std::string sys_str = line.substr(0, 1);
            if (sys_str != "G" && sys_str != "C") continue;

            int prn = 0;
            try { prn = std::stoi(line.substr(1, 2)); }
            catch (...) { continue; }

            SatelliteObservation sat_obs;
            sat_obs.prn = prn;
            sat_obs.system = (sys_str == "G") ? "GPS" : "BDS";

            const auto& type_map = obs_types_map[sys_str];
            for (auto const& item : type_map) {
                int col_idx = item.first;
                SignalType sig_type = item.second;
                int offset = 3 + col_idx * 16;
                if (line.length() < offset + 14) break;
                double val = str2num(line, offset, 14);
                if (val == 0.0) continue;

                if (val > 1e6 && val < 5e7) sat_obs.pseudoranges[sig_type] = val;
                else if (std::abs(val) > 1e5 || (val > 0 && val < 1e6 && sys_str == "G")) sat_obs.carrier_phases[sig_type] = val;
                else if (std::abs(val) < 20000) sat_obs.dopplers[sig_type] = val;
            }
            epoch_obs.satellites.push_back(sat_obs);
        }
        // === RINEX 2 Epoch Start ===
        else if (rinex_ver < 2.99 && line.length() > 25 &&
            (line.substr(0, 1) == " " && std::isdigit(line[1]))) {

            if (epoch_valid) {
                if (is_rover) processEpochSolution(epoch_obs);
                else obs_storage[epoch_obs.sow] = epoch_obs;
            }

            epoch_obs.satellites.clear();
            int year = std::stoi(line.substr(1, 2));
            if (year < 80) year += 2000; else year += 1900;
            int month = std::stoi(line.substr(4, 2));
            int day = std::stoi(line.substr(7, 2));
            int hour = std::stoi(line.substr(10, 2));
            int min = std::stoi(line.substr(13, 2));
            double sec = std::stod(line.substr(15, 11));
            epoch_obs.sow = ymd2gpst(year, month, day, hour, min, sec, epoch_obs.week);

            int num_sats = std::stoi(line.substr(29, 3));
            std::vector<std::string> sat_ids;

            int offset = 32;
            while (offset + 3 <= line.length() && sat_ids.size() < num_sats) {
                sat_ids.push_back(line.substr(offset, 3));
                offset += 3;
            }
            while (sat_ids.size() < num_sats && std::getline(file, line)) {
                offset = 32;
                while (offset + 3 <= line.length() && sat_ids.size() < num_sats) {
                    sat_ids.push_back(line.substr(offset, 3));
                    offset += 3;
                }
            }

            for (const std::string& sat_id_str : sat_ids) {
                std::string sys_char = "G";
                if (!std::isdigit(sat_id_str[0]) && sat_id_str[0] != ' ') sys_char = sat_id_str.substr(0, 1);

                int prn = 0;
                try {
                    std::string prn_str = std::isdigit(sat_id_str[0]) ? sat_id_str : sat_id_str.substr(1);
                    prn = std::stoi(prn_str);
                }
                catch (...) { prn = 0; }

                if (prn == 0) continue;

                std::string map_key = "G";
                if (sys_char == "C") map_key = "C";

                SatelliteObservation sat_obs;
                sat_obs.prn = prn;
                sat_obs.system = (map_key == "G") ? "GPS" : "BDS";

                const auto& type_map = obs_types_map[map_key];
                int total_types_expected = 0;
                if (!type_map.empty()) total_types_expected = type_map.rbegin()->first + 1;

                int types_read = 0;
                std::string data_line;

                while (types_read < total_types_expected) {
                    if (!std::getline(file, data_line)) break;
                    for (int k = 0; k < 5 && types_read < total_types_expected; ++k) {
                        if (type_map.count(types_read)) {
                            SignalType st = type_map.at(types_read);
                            int start_col = k * 16;
                            if (start_col + 14 <= data_line.length()) {
                                double val = str2num(data_line, start_col, 14);
                                if (val != 0.0) {
                                    if (val > 1e6 && val < 5e7) sat_obs.pseudoranges[st] = val;
                                    else if (std::abs(val) > 1e5) sat_obs.carrier_phases[st] = val;
                                    else if (std::abs(val) < 20000) sat_obs.dopplers[st] = val;
                                }
                            }
                        }
                        types_read++;
                    }
                }
                epoch_obs.satellites.push_back(sat_obs);
            }
            epoch_valid = true;
        }
    }

    // Process Last Epoch
    if (epoch_valid) {
        if (is_rover) processEpochSolution(epoch_obs);
        else obs_storage[epoch_obs.sow] = epoch_obs;
    }
}

/**
 * @brief 处理单历元 SPP/RTK 并输出
 */
void Oem7Decoder::processEpochSolution(const EpochObservation& epoch_obs) {
    if (perform_spp(epoch_obs, gps_ephemeris, bds_ephemeris, current_solution)) {
        stats.obsCalculated++;
        std::string utc_time_str = gpsTimeToUTC(current_solution.week, current_solution.sow);

        const double ref_x = use_custom_reference ? reference_xyz[0] : base_station_xyz[0];
        const double ref_y = use_custom_reference ? reference_xyz[1] : base_station_xyz[1];
        const double ref_z = use_custom_reference ? reference_xyz[2] : base_station_xyz[2];

        double spp_x = current_solution.x, spp_y = current_solution.y, spp_z = current_solution.z;
        double dX_spp = spp_x - ref_x, dY_spp = spp_y - ref_y, dZ_spp = spp_z - ref_z;
        double dist_spp = std::sqrt(dX_spp * dX_spp + dY_spp * dY_spp + dZ_spp * dZ_spp);

        std::string status_str = "NONE";
        double rtk_x = spp_x, rtk_y = spp_y, rtk_z = spp_z;
        double dX_rtk = dX_spp, dY_rtk = dY_spp, dZ_rtk = dZ_spp, dist_rtk = dist_spp;

        if (base_log_loaded) {
            auto it = base_observations.lower_bound(epoch_obs.sow - 0.1);
            if (it != base_observations.end() && std::fabs(it->first - epoch_obs.sow) < 0.2) {
                RTKStatus rtk_status = perform_rtk(epoch_obs, it->second, gps_ephemeris, bds_ephemeris, base_station_xyz, current_solution);
                if (rtk_status != RTKStatus::NONE) {
                    rtk_x = current_solution.x; rtk_y = current_solution.y; rtk_z = current_solution.z;
                    dX_rtk = rtk_x - ref_x; dY_rtk = rtk_y - ref_y; dZ_rtk = rtk_z - ref_z;
                    dist_rtk = std::sqrt(dX_rtk * dX_rtk + dY_rtk * dY_rtk + dZ_rtk * dZ_rtk);
                    if (rtk_status == RTKStatus::FIX) status_str = "FIX  ";
                    else status_str = "FLOAT";
                }
            }
        }

        std::cout << "--- " << utc_time_str << " --- (RINEX)\n"
            << std::fixed << std::setprecision(4)
            << "  SPP : Err=" << std::setw(8) << dist_spp << " m\n"
            << "  RTK : Err=" << std::setw(8) << dist_rtk << " m | " << status_str << std::endl;

        if (!outputFilename.empty()) {
            std::ofstream out_file(outputFilename, std::ios::app);
            if (out_file.is_open()) {
                out_file << utc_time_str << " " << std::fixed << std::setprecision(2) << current_solution.pdop << " "
                    << std::setprecision(4)
                    << spp_x << " " << spp_y << " " << spp_z << " "
                    << dX_spp << " " << dY_spp << " " << dZ_spp << " " << dist_spp << " "
                    << rtk_x << " " << rtk_y << " " << rtk_z << " "
                    << dX_rtk << " " << dY_rtk << " " << dZ_rtk << " " << dist_rtk << " "
                    << status_str << "\n";
            }
        }
    }
    else {
        std::string utc_time_str = gpsTimeToUTC(epoch_obs.week, epoch_obs.sow);
        if (!outputFilename.empty()) {
            std::ofstream out_file(outputFilename, std::ios::app);
            if (out_file.is_open()) {
                out_file << utc_time_str << " SPP_FAILED_OR_LOW_SATS\n";
            }
        }
    }
}


/**
 * @brief 解析 RINEX 导航电文 (支持 GPS RINEX 2.x 和 GPS/BDS RINEX 3.x)
 */
void Oem7Decoder::parseRinexNav(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) return;

    std::string line;
    double rinex_ver = 3.0; // 默认

    while (std::getline(file, line)) {
        if (line.find("RINEX VERSION / TYPE") != std::string::npos) {
            try { rinex_ver = std::stod(line.substr(0, 9)); }
            catch (...) { rinex_ver = 3.0; }
        }
        if (line.find("END OF HEADER") != std::string::npos) break;
    }

    auto ymd2gpst = [](int y, int m, int d, int h, int n, double s, int& week) -> double {
        if (m <= 2) { y--; m += 12; }
        int J = (int)(365.25 * y) + (int)(30.6001 * (m + 1)) + d + 1720982;
        double total_days = J - 2444245 + (h * 3600 + n * 60 + s) / 86400.0;
        week = (int)(total_days / 7);
        return (total_days - week * 7) * 86400.0;
        };

    while (std::getline(file, line)) {
        if (line.length() < 3) continue;

        int prn = 0;
        std::string sys_char = "G";
        int year = 0, month = 0, day = 0, hour = 0, min = 0;
        double sec = 0.0;

        if (rinex_ver >= 2.99) {
            sys_char = line.substr(0, 1);
            try { prn = std::stoi(line.substr(1, 2)); }
            catch (...) { continue; }
            if (sys_char != "G" && sys_char != "C") {
                for (int i = 0; i < 7; i++) std::getline(file, line);
                continue;
            }
            year = std::stoi(line.substr(4, 4));
            month = std::stoi(line.substr(9, 2));
            day = std::stoi(line.substr(12, 2));
            hour = std::stoi(line.substr(15, 2));
            min = std::stoi(line.substr(18, 2));
            sec = std::stod(line.substr(21, 2));
        }
        else {
            try { prn = std::stoi(line.substr(0, 2)); }
            catch (...) { continue; }
            sys_char = "G";
            if (prn == 0) continue;
            year = std::stoi(line.substr(3, 2));
            if (year < 80) year += 2000; else year += 1900;
            month = std::stoi(line.substr(6, 2));
            day = std::stoi(line.substr(9, 2));
            hour = std::stoi(line.substr(12, 2));
            min = std::stoi(line.substr(15, 2));
            sec = std::stod(line.substr(17, 5));
        }

        int offset_clk = (rinex_ver >= 2.99) ? 23 : 22;
        int step = 19;
        Ephemeris eph = { 0 };
        eph.prn = prn;

        eph.af0 = str2num(line, offset_clk, step);
        eph.af1 = str2num(line, offset_clk + step, step);
        eph.af2 = str2num(line, offset_clk + step * 2, step);

        int toc_week = 0;
        eph.toc = ymd2gpst(year, month, day, hour, min, sec, toc_week);
        eph.week = toc_week;

        int data_col = (rinex_ver >= 2.99) ? 4 : 3;

        if (!std::getline(file, line)) break;
        eph.iode = (int)str2num(line, data_col, 19);
        eph.crs = str2num(line, data_col + 19, 19);
        eph.delta_n = str2num(line, data_col + 38, 19);
        eph.M0 = str2num(line, data_col + 57, 19);

        if (!std::getline(file, line)) break;
        eph.cuc = str2num(line, data_col, 19);
        eph.e = str2num(line, data_col + 19, 19);
        eph.cus = str2num(line, data_col + 38, 19);
        eph.sqrtA = str2num(line, data_col + 57, 19);

        if (!std::getline(file, line)) break;
        eph.toe = str2num(line, data_col, 19);
        eph.cic = str2num(line, data_col + 19, 19);
        eph.OMEGA0 = str2num(line, data_col + 38, 19);
        eph.cis = str2num(line, data_col + 57, 19);

        if (!std::getline(file, line)) break;
        eph.i0 = str2num(line, data_col, 19);
        eph.crc = str2num(line, data_col + 19, 19);
        eph.omega = str2num(line, data_col + 38, 19);
        eph.OMEGADot = str2num(line, data_col + 57, 19);

        if (!std::getline(file, line)) break;
        eph.iDot = str2num(line, data_col, 19);
        double l2_codes = str2num(line, data_col + 19, 19);
        double gps_week_val = str2num(line, data_col + 38, 19);
        eph.week = (int)gps_week_val;
        double l2_flag = str2num(line, data_col + 57, 19);

        if (!std::getline(file, line)) break;
        eph.sv_health = (int)str2num(line, data_col, 19);
        eph.tgd = str2num(line, data_col + 19, 19);
        eph.tgd1 = eph.tgd;
        eph.tgd2 = str2num(line, data_col + 38, 19);

        if (!std::getline(file, line)) break;

        if (sys_char == "G") {
            gps_ephemeris[prn] = eph;
        }
        else if (sys_char == "C") {
            bds_ephemeris[prn] = eph;
        }
    }
}

void Oem7Decoder::mapRinexSignalType(double ver, const std::string& sys, const std::vector<std::string>& types, std::map<int, SignalType>& type_map) {
    for (size_t i = 0; i < types.size(); ++i) {
        std::string type = types[i];
        SignalType st = SignalType::UNKNOWN;

        if (sys == "G") {
            // RINEX 3
            if (type == "C1C" || type == "L1C" || type == "C1W" || type == "S1C") st = SignalType::GPS_L1;
            else if (type == "C2W" || type == "L2W" || type == "C2P" || type == "L2P" || type == "C2X" || type == "L2X") st = SignalType::GPS_L2;

            // RINEX 2 兼容性增强
            if (ver < 2.99 || type.length() == 2) {
                if (type == "C1" || type == "L1" || type == "P1") st = SignalType::GPS_L1;
                else if (type == "P2" || type == "L2" || type == "C2") st = SignalType::GPS_L2;
            }
        }
        else if (sys == "C") {
            // RINEX 3
            if (type == "C2I" || type == "L2I" || type == "C1I" || type == "L1I") st = SignalType::BDS_B1;
            else if (type == "C7I" || type == "L7I" || type == "C2b" || type == "L2b") st = SignalType::BDS_B2;
            else if (type == "C6I" || type == "L6I") st = SignalType::BDS_B3;

            // RINEX 2
            if (ver < 2.99 || type.length() == 2) {
                if (type == "C1" || type == "L1" || type == "B1") st = SignalType::BDS_B1;
                else if (type == "C2" || type == "L2" || type == "B2") st = SignalType::BDS_B2;
                else if (type == "C3" || type == "L3" || type == "B3") st = SignalType::BDS_B3;
            }
        }

        if (st != SignalType::UNKNOWN) {
            type_map[i] = st;
        }
    }
}


// =========================================================
// 2. OEM7 二进制处理核心逻辑 (完整恢复)
// =========================================================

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

void Oem7Decoder::processLogFile() {
    std::ifstream file(roverLogFilename, std::ios::binary);
    if (!file) {
        std::cerr << "错误: 无法打开文件 " << roverLogFilename << std::endl;
        return;
    }

    if (!outputFilename.empty()) {
        std::ofstream out_file(outputFilename);
        if (!out_file) {
            std::cerr << "警告: 无法创建输出文件 " << outputFilename << std::endl;
        }
        else {
            out_file << "Time(UTC) PDOP "
                << "SPP_X SPP_Y SPP_Z SPP_dX SPP_dY SPP_dZ SPP_3D_Err "
                << "RTK_X RTK_Y RTK_Z RTK_dX RTK_dY RTK_dZ RTK_3D_Err RTK_Status\n";
            out_file.close();
        }
    }

    Oem7Header header;
    while (file) {
        if (parseHeader(file, header))
        {
            stats.messagesFound++;
            stats.messageCounts[header.messageId]++;

            std::vector<uint8_t> messageBuffer(header.messageLength);
            file.read(reinterpret_cast<char*>(messageBuffer.data()), header.messageLength);

            uint32_t received_crc;
            file.read(reinterpret_cast<char*>(&received_crc), sizeof(received_crc));
            if (!file) break;

            std::vector<uint8_t> crc_buffer(header.headerLength + header.messageLength);
            memcpy(crc_buffer.data(), &header, header.headerLength);
            memcpy(crc_buffer.data() + header.headerLength, messageBuffer.data(), header.messageLength);
            uint32_t calculated_crc = calculateBlockCRC32(crc_buffer);

            if (calculated_crc == received_crc) {
                stats.crcSuccess++;
                switch (header.messageId) {
                case 43:
                    parseRange(messageBuffer, header.week, header.msOfWeek);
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

void Oem7Decoder::parseRange(const std::vector<uint8_t>& buffer, uint16_t week, uint32_t msOfWeek) {
    if (!is_spp_initialized) return;

    EpochObservation current_epoch_obs = parseRangeMessage(buffer, week, msOfWeek);
    if (current_epoch_obs.satellites.size() < 4) return;

    const double ref_x = use_custom_reference ? reference_xyz[0] : base_station_xyz[0];
    const double ref_y = use_custom_reference ? reference_xyz[1] : base_station_xyz[1];
    const double ref_z = use_custom_reference ? reference_xyz[2] : base_station_xyz[2];
    std::string utc_time_str = "";

    if (perform_spp(current_epoch_obs, gps_ephemeris, bds_ephemeris, current_solution))
    {
        stats.obsCalculated++;
        utc_time_str = gpsTimeToUTC(current_solution.week, current_solution.sow);

        double spp_x = current_solution.x;
        double spp_y = current_solution.y;
        double spp_z = current_solution.z;
        double spp_pdop = current_solution.pdop;

        double dX_spp = spp_x - ref_x;
        double dY_spp = spp_y - ref_y;
        double dZ_spp = spp_z - ref_z;
        double dist_spp = std::sqrt(dX_spp * dX_spp + dY_spp * dY_spp + dZ_spp * dZ_spp);

        RTKStatus rtk_status = RTKStatus::NONE;
        std::string status_str = "NONE";
        double dX_rtk = 0.0, dY_rtk = 0.0, dZ_rtk = 0.0, dist_rtk = 0.0;
        double rtk_x = 0.0, rtk_y = 0.0, rtk_z = 0.0;

        if (base_log_loaded) {
            auto base_it = base_observations.find(current_epoch_obs.sow);
            if (base_it != base_observations.end()) {
                const EpochObservation& base_epoch_obs = base_it->second;

                rtk_status = perform_rtk(current_epoch_obs, base_epoch_obs,
                    gps_ephemeris, bds_ephemeris,
                    base_station_xyz, current_solution);

                if (rtk_status != RTKStatus::NONE) {
                    rtk_x = current_solution.x;
                    rtk_y = current_solution.y;
                    rtk_z = current_solution.z;

                    dX_rtk = rtk_x - ref_x;
                    dY_rtk = rtk_y - ref_y;
                    dZ_rtk = rtk_z - ref_z;
                    dist_rtk = std::sqrt(dX_rtk * dX_rtk + dY_rtk * dY_rtk + dZ_rtk * dZ_rtk);

                    switch (rtk_status) {
                    case RTKStatus::FLOAT: status_str = "FLOAT"; break;
                    case RTKStatus::FIX:   status_str = "FIX  "; break;
                    default: break;
                    }
                }
                else {
                    rtk_x = spp_x; rtk_y = spp_y; rtk_z = spp_z;
                    dX_rtk = dX_spp; dY_rtk = dY_spp; dZ_rtk = dZ_spp; dist_rtk = dist_spp;
                }
            }
        }
        else {
            rtk_x = spp_x; rtk_y = spp_y; rtk_z = spp_z;
            dX_rtk = dX_spp; dY_rtk = dY_spp; dZ_rtk = dZ_spp; dist_rtk = dist_spp;
        }

        std::cout << "--- " << utc_time_str << " ---\n"
            << std::fixed << std::setprecision(4)
            << "  Ref : X=" << ref_x << ", Y=" << ref_y << ", Z=" << ref_z << "\n"
            << "  SPP : X=" << spp_x << ", Y=" << spp_y << ", Z=" << spp_z
            << " | Err=" << std::setw(8) << dist_spp << " m\n"
            << "  RTK : X=" << rtk_x << ", Y=" << rtk_y << ", Z=" << rtk_z
            << " | Err=" << std::setw(8) << dist_rtk << " m | " << status_str
            << std::endl;

        if (!outputFilename.empty()) {
            std::ofstream out_file(outputFilename, std::ios::app);
            if (out_file.is_open()) {
                out_file << utc_time_str << " "
                    << std::fixed << std::setprecision(2) << spp_pdop << " "
                    << std::setprecision(4)
                    << spp_x << " " << spp_y << " " << spp_z << " "
                    << dX_spp << " " << dY_spp << " " << dZ_spp << " " << dist_spp << " "
                    << rtk_x << " " << rtk_y << " " << rtk_z << " "
                    << dX_rtk << " " << dY_rtk << " " << dZ_rtk << " " << dist_rtk << " "
                    << status_str << "\n";
            }
        }
    }
}

void Oem7Decoder::parseGpsEphem(const std::vector<uint8_t>& buffer) {
    if (buffer.size() < 204) return;
    const uint8_t* p = buffer.data();
    Ephemeris eph = {};

    uint32_t prn_32, health_32, iode1_32, iode2_32, week_32;

    memcpy(&prn_32, p, 4); eph.prn = prn_32;
    if (eph.prn == 0) return;

    memcpy(&health_32, p + 12, 4); eph.sv_health = health_32;
    memcpy(&iode1_32, p + 16, 4);
    memcpy(&iode2_32, p + 20, 4);
    eph.iodc = iode1_32;
    eph.iode = iode2_32;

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
    memcpy(&aodc_32, p + 36, 4); eph.iodc = aodc_32;
    uint32_t toc_32;
    memcpy(&toc_32, p + 40, 4);
    eph.toc = static_cast<double>(toc_32);
    memcpy(&eph.af0, p + 44, 8);
    memcpy(&eph.af1, p + 52, 8);
    memcpy(&eph.af2, p + 60, 8);
    memcpy(&aode_32, p + 68, 4); eph.iode = aode_32;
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

void Oem7Decoder::parseBestPos(const std::vector<uint8_t>& buffer) {
    if (buffer.size() < 32) return;
    const uint8_t* p = buffer.data();

    double lat_deg, lon_deg, hgt;
    memcpy(&lat_deg, p + 8, 8);
    memcpy(&lon_deg, p + 16, 8);
    memcpy(&hgt, p + 24, 8);

    if (std::fabs(lat_deg) > 90 || std::fabs(lon_deg) > 180) {
        return;
    }

    double lat_rad = lat_deg * PI / 180.0;
    double lon_rad = lon_deg * PI / 180.0;

    if (!reference_position.is_available) {
        pos2ecef(lat_rad, lon_rad, hgt, reference_position.xyz);
        reference_position.blh[0] = lat_rad;
        reference_position.blh[1] = lon_rad;
        reference_position.blh[2] = hgt;
        reference_position.is_available = true;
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

uint32_t Oem7Decoder::calculateBlockCRC32(const std::vector<uint8_t>& buffer) {
    uint32_t crc = 0;
    for (uint8_t byte : buffer) {
        crc ^= byte;
        for (int j = 0; j < 8; j++) {
            if (crc & 1)
                crc = (crc >> 1) ^ CRC32_POLYNOMIAL;
            else
                crc >>= 1;
        }
    }
    return crc;
}

void Oem7Decoder::printSummary() {
    std::cout << "\n--- 处理摘要 ---\n";
    std::cout << "找到的消息总数:         " << stats.messagesFound << "\n";
    std::cout << "CRC 成功/失败:       " << stats.crcSuccess << " / " << stats.crcFail << "\n";
    std::cout << "SPP解算成功次数: " << stats.obsCalculated << "\n";
    std::cout << "GPS 星历数:   " << stats.gpsEphemerisStored << "\n";
    std::cout << "BDS 星历数:   " << stats.bdsEphemerisStored << "\n";
    std::cout << "--------------------------\n";
}

EpochObservation Oem7Decoder::parseRangeMessage(const std::vector<uint8_t>& buffer,
    uint16_t week, uint32_t msOfWeek) {

    EpochObservation current_epoch_obs{}; // 修复初始化
    current_epoch_obs.week = week;
    current_epoch_obs.sow = msOfWeek / 1000.0;

    uint32_t numObs;
    memcpy(&numObs, buffer.data(), sizeof(numObs));
    if (numObs == 0) return current_epoch_obs;

    std::map<std::pair<std::string, int>, SatelliteObservation> epoch_sat_data;
    const int single_obs_size = 44;
    for (uint32_t i = 0; i < numObs; ++i) {
        RangeObservation obs{};
        const uint8_t* p = buffer.data() + 4 + i * single_obs_size;

        memcpy(&obs.prn, p + 0, sizeof(obs.prn));
        memcpy(&obs.pseudorange, p + 4, sizeof(obs.pseudorange));
        memcpy(&obs.adr, p + 16, sizeof(obs.adr));
        memcpy(&obs.doppler, p + 28, sizeof(obs.doppler));
        memcpy(&obs.chanTrackStatus, p + 40, sizeof(obs.chanTrackStatus));

        std::string system = getSystemFromChanStatus(obs.chanTrackStatus);
        if (system != "GPS" && system != "BDS") continue;
        SignalType signal = getSignalTypeFromChanStatus(obs.chanTrackStatus);
        if (signal == SignalType::UNKNOWN) continue;

        std::pair<std::string, int> sat_key = { system, (int)obs.prn };
        epoch_sat_data[sat_key].prn = (int)obs.prn;
        epoch_sat_data[sat_key].system = system;
        epoch_sat_data[sat_key].pseudoranges[signal] = obs.pseudorange;
        epoch_sat_data[sat_key].carrier_phases[signal] = -obs.adr;
        epoch_sat_data[sat_key].dopplers[signal] = obs.doppler;
    }

    for (auto const& pair : epoch_sat_data) {
        current_epoch_obs.satellites.push_back(pair.second);
    }
    return current_epoch_obs;
}

void Oem7Decoder::loadBaseStationLog(const std::string& base_filename) {
    std::ifstream file(base_filename, std::ios::binary);
    if (!file) {
        std::cerr << "错误: 无法打开基准站文件 " << base_filename << std::endl;
        return;
    }

    Oem7Header header;
    while (file) {
        if (parseHeader(file, header)) {
            stats.messagesFound++;
            stats.messageCounts[header.messageId]++;

            std::vector<uint8_t> messageBuffer(header.messageLength);
            file.read(reinterpret_cast<char*>(messageBuffer.data()), header.messageLength);

            uint32_t received_crc;
            file.read(reinterpret_cast<char*>(&received_crc), sizeof(received_crc));
            if (!file) break;

            std::vector<uint8_t> crc_buffer(header.headerLength + header.messageLength);
            memcpy(crc_buffer.data(), &header, header.headerLength);
            memcpy(crc_buffer.data() + header.headerLength, messageBuffer.data(), header.messageLength);

            uint32_t calculated_crc = calculateBlockCRC32(crc_buffer);

            if (calculated_crc == received_crc) {
                stats.crcSuccess++;
                switch (header.messageId) {
                case 43: {
                    EpochObservation obs = parseRangeMessage(messageBuffer, header.week, header.msOfWeek);
                    if (!obs.satellites.empty()) {
                        base_observations[obs.sow] = obs;
                    }
                    break;
                }
                case 7:
                    parseGpsEphem(messageBuffer);
                    break;
                case 1696:
                    parseBdsEphem(messageBuffer);
                    break;
                default:
                    break;
                }
            }
            else {
                stats.crcFail++;
            }
        }
    }
    base_log_loaded = true;
}
static double str2num_safe(const std::string& s, int i, int n) {
    if (s.length() < i + n) return 0.0;
    std::string sub = s.substr(i, n);
    try {
        return std::stod(sub);
    }
    catch (...) {
        return 0.0;
    }
}

bool Oem7Decoder::readRinexHeaderCoords(const std::string& filename, double* xyz) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "[Error] Cannot open RINEX file for header scan: " << filename << std::endl;
        return false;
    }

    std::string line;
    bool found = false;

    while (std::getline(file, line)) {
        // 查找 APPROX POSITION XYZ 标记
        if (line.find("APPROX POSITION XYZ") != std::string::npos) {
            // RINEX 格式规定：X(0-14), Y(14-28), Z(28-42)
            xyz[0] = str2num_safe(line, 0, 14);
            xyz[1] = str2num_safe(line, 14, 14);
            xyz[2] = str2num_safe(line, 28, 14);
            found = true;
            break; // 找到后立即退出，不再读取后续内容
        }

        // 如果读到了头文件结束标记还没找到，就停止
        if (line.find("END OF HEADER") != std::string::npos) {
            break;
        }
    }

    file.close();
    return found;
}