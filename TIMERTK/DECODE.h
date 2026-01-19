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
#include "RTK.h"
#include <winsock2.h>
#include <ws2tcpip.h>
#pragma comment(lib, "ws2_32.lib")
class Oem7Decoder
{
public:
    Oem7Decoder(const std::string& source_id);
    ~Oem7Decoder();
    void runNetworkMode(const std::string& rover_ip, int rover_port,
        const std::string& base_ip = "", int base_port = 0);
    void setBaseStationCoords(double x, double y, double z);
    void setReferenceCoordinates(double x, double y, double z);
    void setOutputFile(const std::string& filename);
private:
    SOCKET connectSocket(const std::string& ip, int port);
    void processBufferedObservations();
    void processBuffer(std::vector<uint8_t>& buffer, bool is_base);
    std::map<double, EpochObservation> rover_observations;
    void handleDecodedMessage(const Oem7Header& header, const std::vector<uint8_t>& msg_body, bool is_base);

    void parseRange(const std::vector<uint8_t>& buffer, uint16_t week, uint32_t msOfWeek, bool is_base);
    void parseGpsEphem(const std::vector<uint8_t>& buffer);
    void parseBdsEphem(const std::vector<uint8_t>& buffer);
    void parseBestPos(const std::vector<uint8_t>& buffer);

    uint32_t calculateBlockCRC32(const std::vector<uint8_t>& buffer);

    std::string roverLogFilename;
    std::string outputFilename;
    ProcessStats stats;

    std::map<int, Ephemeris> gps_ephemeris;
    std::map<int, Ephemeris> bds_ephemeris;

    PositionSolution current_solution;
    ReferencePosition reference_position;
    bool is_spp_initialized = false;

    double base_station_xyz[3] = { 0.0, 0.0, 0.0 };
    double reference_xyz[3] = { 0.0, 0.0, 0.0 };
    bool use_custom_reference = false;

    SOCKET rover_socket = INVALID_SOCKET;
    SOCKET base_socket = INVALID_SOCKET;
    std::vector<uint8_t> rover_buffer;
    std::vector<uint8_t> base_buffer;

    std::map<double, EpochObservation> base_observations;
    const double MAX_WAIT_LATENCY = 5.0;
    static const uint32_t CRC32_POLYNOMIAL = 0xEDB88320L;
};
#endif