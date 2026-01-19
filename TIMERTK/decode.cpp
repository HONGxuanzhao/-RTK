#include "DECODE.h"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstring>
#include "satpos.h"
static bool winsock_initialized = false;
static void initWinsock() {
    if (!winsock_initialized) {
        WSADATA wsaData;
        int iResult = WSAStartup(MAKEWORD(2, 2), &wsaData);
        if (iResult != 0) {
            std::cerr << "WSAStartup failed: " << iResult << std::endl;
        }
        else {
            winsock_initialized = true;
        }
    }
}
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

    if (system == 0) { // GPS 系统信号映射
        switch (signal) {
        case 0: return SignalType::GPS_L1; // L1 C/A
        case 5: return SignalType::GPS_L2; // L2 P(Y)
        case 17: return SignalType::GPS_L2; // L2C (M)
        default: return SignalType::UNKNOWN;
        }
    }
    else if (system == 4) { // BDS 系统信号映射
        switch (signal) {
        case 0: return SignalType::BDS_B1; // B1I
        case 1: return SignalType::BDS_B2; // B2I
        case 2: return SignalType::BDS_B3; // B3I
        default: return SignalType::UNKNOWN;
        }
    }
    return SignalType::UNKNOWN;
}
// 构造函数：初始化日志文件名和解算状态
Oem7Decoder::Oem7Decoder(const std::string& source_id) : roverLogFilename(source_id), outputFilename("") {
    current_solution = { 0 };
    is_spp_initialized = true;
    initWinsock();
}

// 析构函数：关闭 Socket 连接并清理 Winsock
Oem7Decoder::~Oem7Decoder() {
    if (rover_socket != INVALID_SOCKET) closesocket(rover_socket);
    if (base_socket != INVALID_SOCKET) closesocket(base_socket);
    if (winsock_initialized) WSACleanup();
}

void Oem7Decoder::setOutputFile(const std::string& filename) { outputFilename = filename; }

// 设置基准站已知坐标 (用于 RTK 解算基准)
void Oem7Decoder::setBaseStationCoords(double x, double y, double z) {
    base_station_xyz[0] = x; base_station_xyz[1] = y; base_station_xyz[2] = z;
}

// 设置参考真值坐标 (用于计算误差)
void Oem7Decoder::setReferenceCoordinates(double x, double y, double z) {
    reference_xyz[0] = x; reference_xyz[1] = y; reference_xyz[2] = z;
    use_custom_reference = true;
}
SOCKET Oem7Decoder::connectSocket(const std::string& ip, int port) {
    SOCKET sock = socket(AF_INET, SOCK_STREAM, IPPROTO_TCP);
    if (sock == INVALID_SOCKET) {
        std::cerr << "Socket creation failed: " << WSAGetLastError() << std::endl;
        return INVALID_SOCKET;
    }

    sockaddr_in addr;
    addr.sin_family = AF_INET;
    addr.sin_port = htons(port);
    inet_pton(AF_INET, ip.c_str(), &addr.sin_addr);

    std::cout << "正在连接至 " << ip << ":" << port << " ... ";
    if (connect(sock, (sockaddr*)&addr, sizeof(addr)) == SOCKET_ERROR) {
        std::cout << "失败 (Code: " << WSAGetLastError() << ")" << std::endl;
        closesocket(sock);
        return INVALID_SOCKET;
    }
    std::cout << "成功" << std::endl;
    return sock;
}
void Oem7Decoder::runNetworkMode(const std::string& rover_ip, int rover_port,
    const std::string& base_ip, int base_port) {

    // 连接流动站
    rover_socket = connectSocket(rover_ip, rover_port);
    if (rover_socket == INVALID_SOCKET) return;

    // 连接基准站
    bool use_base = (!base_ip.empty() && base_port != 0);
    if (use_base) {
        base_socket = connectSocket(base_ip, base_port);
        if (base_socket == INVALID_SOCKET) {
            std::cout << "警告: 基站连接失败，将仅进行SPP解算。" << std::endl;
            use_base = false;
        }
    }
    // 初始化输出文件头
    if (!outputFilename.empty()) {
        std::ofstream out_file(outputFilename);
        if (out_file) {
            out_file << "Time(UTC)                 PDOP SPP_X SPP_Y SPP_Z SPP_dX SPP_dY SPP_dZ SPP_3D_Err RTK_X RTK_Y RTK_Z RTK_dX RTK_dY RTK_dZ RTK_3D_Err RTK_Status\n";
        }
    }
    std::cout << "开始接收网络数据流... (按 Ctrl+C 停止)" << std::endl;

    char temp_buf[8192];
    while (true) {
        fd_set read_fds;
        FD_ZERO(&read_fds);
        FD_SET(rover_socket, &read_fds);
        if (use_base) FD_SET(base_socket, &read_fds);

        // 设置 select 超时时间为 1秒
        timeval timeout = { 1, 0 };
        int activity = select(0, &read_fds, NULL, NULL, &timeout);

        if (activity == SOCKET_ERROR) {
            std::cerr << "Select error: " << WSAGetLastError() << std::endl;
            break;
        }

        // 处理流动站数据
        if (FD_ISSET(rover_socket, &read_fds)) {
            int bytes_read = recv(rover_socket, temp_buf, sizeof(temp_buf), 0);
            if (bytes_read <= 0) { std::cout << "流动站连接断开" << std::endl; break; }

            rover_buffer.insert(rover_buffer.end(), temp_buf, temp_buf + bytes_read);
            processBuffer(rover_buffer, false); // false 表示这是 Rover 数据
        }

        // 处理基准站数据
        if (use_base && FD_ISSET(base_socket, &read_fds)) {
            int bytes_read = recv(base_socket, temp_buf, sizeof(temp_buf), 0);
            if (bytes_read <= 0) { std::cout << "基准站连接断开" << std::endl; use_base = false; }
            else {
                base_buffer.insert(base_buffer.end(), temp_buf, temp_buf + bytes_read);
                processBuffer(base_buffer, true); // true 表示这是 Base 数据
            }
        }
    }
}
void Oem7Decoder::processBuffer(std::vector<uint8_t>& buffer, bool is_base) {
    while (buffer.size() >= sizeof(Oem7Header)) {
        // 1. 寻找同步头 (0xAA 0x44 0x12)
        bool sync_found = false;
        size_t sync_idx = 0;
        for (size_t i = 0; i < buffer.size() - 3; ++i) {
            if (buffer[i] == 0xAA && buffer[i + 1] == 0x44 && buffer[i + 2] == 0x12) {
                sync_idx = i;
                sync_found = true;
                break;
            }
        }

        // 如果没找到同步头，丢弃前面的垃圾数据
        if (!sync_found) {
            if (buffer.size() > 3) {
                buffer.erase(buffer.begin(), buffer.end() - 3);
            }
            return;
        }

        // 对齐 buffer 到同步头开始位置
        if (sync_idx > 0) {
            buffer.erase(buffer.begin(), buffer.begin() + sync_idx);
        }

        if (buffer.size() < sizeof(Oem7Header)) return;

        // 2. 读取头部信息
        Oem7Header header;
        memcpy(&header, buffer.data(), sizeof(Oem7Header));

        // 计算完整包长度 = 头长 + 消息体长 + CRC(4字节)
        uint32_t total_packet_len = header.headerLength + header.messageLength + 4;

        if (buffer.size() < total_packet_len) return; // 数据包尚未接收完整

        // 3. 提取完整数据包并进行 CRC 校验
        std::vector<uint8_t> packet(buffer.begin(), buffer.begin() + total_packet_len);

        // 计算 CRC (包含头部和消息体，不包含最后的4字节CRC值)
        uint32_t calc_crc = calculateBlockCRC32(std::vector<uint8_t>(packet.begin(), packet.end() - 4));
        uint32_t recv_crc;
        memcpy(&recv_crc, packet.data() + total_packet_len - 4, 4);

        if (calc_crc == recv_crc) {
            // 校验通过，提取消息体并处理
            std::vector<uint8_t> body(packet.begin() + header.headerLength, packet.end() - 4);
            handleDecodedMessage(header, body, is_base);
            stats.crcSuccess++;
        }
        else {
            stats.crcFail++;
            // CRC 失败，仅丢弃同步头，重新寻找下一个同步头（避免丢弃整个包导致的漏包）
            buffer.erase(buffer.begin());
            continue;
        }

        // 移除已处理的数据包
        buffer.erase(buffer.begin(), buffer.begin() + total_packet_len);
    }
}

/*
 * 根据 Message ID 调用相应的解析函数
 * ID 7: GPS Ephemeris (星历)
 * ID 1696: BDS Ephemeris (北斗星历)
 * ID 43: RANGE (观测值)
 * ID 42: BESTPOS (最佳位置，仅用于获取基站或参考坐标)
 */
void Oem7Decoder::handleDecodedMessage(const Oem7Header& header, const std::vector<uint8_t>& body, bool is_base) {
    switch (header.messageId) {
    case 7:
        parseGpsEphem(body);
        break;
    case 1696:
        parseBdsEphem(body);
        break;
    case 43:
        parseRange(body, header.week, header.msOfWeek, is_base);
        break;
    case 42:
        if (!is_base) parseBestPos(body);
        break;
    default:
        break;
    }
}
void Oem7Decoder::processBufferedObservations() {
    if (rover_observations.empty()) return;

    // 获取基准站缓冲区中最新的时间，用于判断数据延迟
    double latest_base_time = 0.0;
    if (!base_observations.empty()) {
        latest_base_time = base_observations.rbegin()->first;
    }

    // 遍历流动站缓冲区
    for (auto it = rover_observations.begin(); it != rover_observations.end(); ) {
        double rover_time = it->first;
        EpochObservation& rover_obs = it->second;

        // 查找对应时刻的基站数据 (允许 0.05秒 的误差)
        auto base_it = base_observations.lower_bound(rover_time - 0.05);

        bool match_found = false;
        if (base_it != base_observations.end() && std::fabs(base_it->first - rover_time) < 0.05) {
            match_found = true;
        }

        bool should_solve = false;
        bool can_do_rtk = false;

        if (match_found) {
            should_solve = true;
            can_do_rtk = true; // 基站数据同步成功，可以进行 RTK
        }
        else {
            // 如果基站数据延迟过大或没有基站数据，则只进行 SPP
            if (latest_base_time > rover_time + MAX_WAIT_LATENCY || (latest_base_time == 0 && rover_observations.size() > 10)) {
                should_solve = true;
                can_do_rtk = false; // 强制 SPP
            }
            else {
                // 等待基站数据到来，暂停处理后续数据
                break;
            }
        }

        if (should_solve) {
            if (rover_obs.satellites.size() >= 4) { // 至少需4颗卫星进行定位

                if (perform_spp(rover_obs, gps_ephemeris, bds_ephemeris, current_solution)) {

                    std::string utc_str = gpsTimeToUTC(rover_obs.week, rover_obs.sow);

                    double spp_x = current_solution.x;
                    double spp_y = current_solution.y;
                    double spp_z = current_solution.z;
                    double spp_pdop = current_solution.pdop;

                    // 确定参考坐标 (优先使用自定义参考真值，否则使用基站坐标)
                    double ref_x = use_custom_reference ? reference_xyz[0] : base_station_xyz[0];
                    double ref_y = use_custom_reference ? reference_xyz[1] : base_station_xyz[1];
                    double ref_z = use_custom_reference ? reference_xyz[2] : base_station_xyz[2];
                    // 计算 SPP 误差向量 dX = X_est - X_ref
                    double spp_dX = spp_x - ref_x;
                    double spp_dY = spp_y - ref_y;
                    double spp_dZ = spp_z - ref_z;
                    // 计算 3D 误差
                    double spp_err = std::sqrt(spp_dX * spp_dX + spp_dY * spp_dY + spp_dZ * spp_dZ);
                    RTKStatus status = RTKStatus::NONE;
                    double rtk_x = spp_x, rtk_y = spp_y, rtk_z = spp_z;
                    double rtk_dX = spp_dX, rtk_dY = spp_dY, rtk_dZ = spp_dZ;
                    double rtk_err = spp_err;
                    std::string status_str = "SPP";
                    if (can_do_rtk) {
                        status = perform_rtk(rover_obs, base_it->second, gps_ephemeris, bds_ephemeris, base_station_xyz, current_solution);

                        if (status != RTKStatus::NONE) {
                            rtk_x = current_solution.x; rtk_y = current_solution.y; rtk_z = current_solution.z;
                            // 计算 RTK 误差
                            rtk_dX = rtk_x - ref_x;
                            rtk_dY = rtk_y - ref_y;
                            rtk_dZ = rtk_z - ref_z;
                            rtk_err = std::sqrt(rtk_dX * rtk_dX + rtk_dY * rtk_dY + rtk_dZ * rtk_dZ);

                            if (status == RTKStatus::FIX) status_str = "FIX";   // 固定解 (高精度)
                            else if (status == RTKStatus::FLOAT) status_str = "FLOAT"; // 浮点解
                        }
                    }

                    // 控制台输出
                    std::cout << "[" << utc_str << "] "
                        << "SPP Err: " << std::fixed << std::setprecision(3) << spp_err << "m | "
                        << "RTK Err: " << rtk_err << "m (" << status_str << ") "
                        << "Sats: " << rover_obs.satellites.size() << std::endl;

                    // 文件输出
                    if (!outputFilename.empty()) {
                        std::ofstream out_file(outputFilename, std::ios::app);
                        out_file << utc_str << " "
                            << std::fixed << std::setprecision(2) << spp_pdop << " "
                            << std::setprecision(4)
                            << spp_x << " " << spp_y << " " << spp_z << " "
                            << spp_dX << " " << spp_dY << " " << spp_dZ << " " << spp_err << " "
                            << rtk_x << " " << rtk_y << " " << rtk_z << " "
                            << rtk_dX << " " << rtk_dY << " " << rtk_dZ << " " << rtk_err << " "
                            << status_str << "\n";
                    }
                }
            }
            // 处理完毕，从缓冲区移除
            it = rover_observations.erase(it);
        }
        else {
            // 数据未就绪，停止遍历
            break;
        }
    }
}

void Oem7Decoder::parseRange(const std::vector<uint8_t>& buffer, uint16_t week, uint32_t msOfWeek, bool is_base) {
    uint32_t numObs;
    if (buffer.size() < 4) return;
    memcpy(&numObs, buffer.data(), sizeof(numObs)); // 观测到的卫星数量

    EpochObservation epoch_obs;
    epoch_obs.week = week;
    double sow = msOfWeek / 1000.0; // 毫秒转换为秒
    epoch_obs.sow = sow;

    // 临时存储每个卫星的不同信号，随后组合
    std::map<std::pair<std::string, int>, SatelliteObservation> temp_obs;
    const int single_obs_size = 44; // 每个观测块的大小

    for (uint32_t i = 0; i < numObs; ++i) {
        if (4 + (i + 1) * single_obs_size > buffer.size()) break;
        const uint8_t* p = buffer.data() + 4 + i * single_obs_size;

        RangeObservation obs{};
        memcpy(&obs.prn, p, 2);
        memcpy(&obs.pseudorange, p + 4, 8);      // 伪距 (米)
        memcpy(&obs.adr, p + 16, 8);             // 累积多普勒范围 (cycles)，即载波相位
        memcpy(&obs.doppler, p + 28, 4);         // 多普勒频移 (Hz)
        memcpy(&obs.chanTrackStatus, p + 40, 4); // 跟踪状态字

        std::string sys = getSystemFromChanStatus(obs.chanTrackStatus);
        SignalType sig = getSignalTypeFromChanStatus(obs.chanTrackStatus);

        if (sys == "UNK" || sig == SignalType::UNKNOWN) continue;

        auto key = std::make_pair(sys, (int)obs.prn);
        temp_obs[key].prn = obs.prn;
        temp_obs[key].system = sys;
        temp_obs[key].pseudoranges[sig] = obs.pseudorange;
        temp_obs[key].carrier_phases[sig] = -obs.adr;
        temp_obs[key].dopplers[sig] = obs.doppler;
    }
    // 筛选双频数据 (RTK 通常需要双频)
    for (auto& pair : temp_obs) {
        bool is_dual = false;
        if (pair.second.system == "GPS")
            is_dual = pair.second.pseudoranges.count(SignalType::GPS_L1) && pair.second.pseudoranges.count(SignalType::GPS_L2);
        else if (pair.second.system == "BDS")
            is_dual = pair.second.pseudoranges.count(SignalType::BDS_B1) && pair.second.pseudoranges.count(SignalType::BDS_B2);

        if (is_dual) epoch_obs.satellites.push_back(pair.second);
    }

    // 存入对应的缓冲区 (Base 或 Rover)
    if (is_base) {
        base_observations[sow] = epoch_obs;
        // 清理过期的基站数据 (保留最近 20秒)
        auto it = base_observations.begin();
        while (it != base_observations.end()) {
            if (it->first < sow - 20.0) {
                it = base_observations.erase(it);
            }
            else {
                ++it;
            }
        }
    }
    else {
        rover_observations[sow] = epoch_obs;
    }
    // 触发解算流程
    processBufferedObservations();
}

void Oem7Decoder::parseGpsEphem(const std::vector<uint8_t>& buffer) {
    if (buffer.size() < 204) return;
    const uint8_t* p = buffer.data();
    Ephemeris eph = {};
    uint32_t prn; memcpy(&prn, p, 4); eph.prn = prn;
    if (eph.prn == 0) return;

    memcpy(&eph.sv_health, p + 12, 4); // 卫星健康状况
    uint32_t iode1, iode2;
    memcpy(&iode1, p + 16, 4); 
    memcpy(&iode2, p + 20, 4);
    eph.iodc = iode1; 
    eph.iode = iode2; // 数据龄期 Issue of Data
    memcpy(&eph.week, p + 24, 4);
    memcpy(&eph.toe, p + 32, 8);      // 星历参考时间toe
    memcpy(&eph.sqrtA, p + 40, 8);    // sqrtA
    memcpy(&eph.delta_n, p + 48, 8);  // Delta n
    memcpy(&eph.M0, p + 56, 8);       // M_0
    memcpy(&eph.e, p + 64, 8);        // e
    memcpy(&eph.omega, p + 72, 8);    // omega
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
    memcpy(&eph.toc, p + 164, 8);     // 卫星钟参考时间toc
    memcpy(&eph.tgd, p + 172, 8);     // 群波延迟TGD
    memcpy(&eph.af0, p + 180, 8);
    memcpy(&eph.af1, p + 188, 8);
    memcpy(&eph.af2, p + 196, 8); // 钟差系数
    gps_ephemeris[eph.prn] = eph;
    stats.gpsEphemerisStored++;
}
void Oem7Decoder::parseBdsEphem(const std::vector<uint8_t>& buffer) {
    if (buffer.size() < 196) return;
    const uint8_t* p = buffer.data();
    Ephemeris eph = {};
    uint32_t prn; 
    memcpy(&prn, p, 4); eph.prn = prn;
    if (eph.prn == 0) return;
    memcpy(&eph.week, p + 4, 4);
    uint32_t svh;
    memcpy(&svh, p + 16, 4);
    eph.sv_health = svh;
    memcpy(&eph.tgd1, p + 20, 8); 
    memcpy(&eph.tgd2, p + 28, 8);
    uint32_t aodc, toc;
    memcpy(&aodc, p + 36, 4);
    eph.iodc = aodc;
    memcpy(&toc, p + 40, 4);
    eph.toc = toc;
    memcpy(&eph.af0, p + 44, 8); 
    memcpy(&eph.af1, p + 52, 8);
    memcpy(&eph.af2, p + 60, 8);
    uint32_t iode;
    memcpy(&iode, p + 68, 4); eph.iode = iode;
    uint32_t toe;
    memcpy(&toe, p + 72, 4); eph.toe = toe;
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
    stats.bdsEphemerisStored++;
}
void Oem7Decoder::parseBestPos(const std::vector<uint8_t>& buffer) {
    if (buffer.size() < 32) return;
    if (reference_position.is_available) return;
    double lat_deg, lon_deg, hgt;
    memcpy(&lat_deg, buffer.data() + 8, 8);
    memcpy(&lon_deg, buffer.data() + 16, 8);
    memcpy(&hgt, buffer.data() + 24, 8);
    double lat = lat_deg * PI / 180.0; // 转换为弧度
    double lon = lon_deg * PI / 180.0;
    pos2ecef(lat, lon, hgt, reference_position.xyz); // 调用坐标转换函数
    reference_position.is_available = true;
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