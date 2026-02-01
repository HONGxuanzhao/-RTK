#include "DECODE.h"
#include <iostream>
#include <iomanip>
#include <cmath>

// 简单的 ECEF 转 BLH (用于显示基站经纬度)
void simple_ecef2pos(const double* r, double* pos) {
    const double a = 6378137.0;
    const double e2 = 0.00669437999014;
    double x = r[0], y = r[1], z = r[2];
    double p = std::sqrt(x * x + y * y);
    double h = 0.0, v = 0.0, lat = 0.0, sinp = 0.0;

    // 简单迭代计算
    double lat0 = std::atan2(z, p * (1 - e2));
    double lat_prev;
    for (int i = 0; i < 5; ++i) {
        lat_prev = lat0;
        sinp = std::sin(lat0);
        v = a / std::sqrt(1 - e2 * sinp * sinp);
        lat0 = std::atan2(z + e2 * v * sinp, p);
        if (std::abs(lat0 - lat_prev) < 1e-12) break;
    }
    lat = lat0;
    double lon = std::atan2(y, x);
    h = p / std::cos(lat) - v;

    pos[0] = lat * 180.0 / 3.1415926535898; // deg
    pos[1] = lon * 180.0 / 3.1415926535898; // deg
    pos[2] = h;
}

int main() {
    // ================= 配置区域 =================
    // 格式选择: 0 = OEM7 Binary, 1 = RINEX
    const int DATA_FORMAT = 1;
    std::string rover_file = "C:\\Users\\ASUS\\Desktop\\DATA\\MOV.24o";
    std::string base_file = "C:\\Users\\ASUS\\Desktop\\DATA\\CSKC300bB.24o";
    std::string nav_file = "C:\\Users\\ASUS\\Desktop\\DATA\\BRDM00DLR_S_20243000000_01D_MN.rnx";
    std::string output_filename = "solution_output.txt";

    double base_x = 0.0, base_y = 0.0, base_z = 0.0;
    // ===========================================

    // --- 1. 确定基站坐标 (自动读取或硬编码) ---
    if (DATA_FORMAT == 1) { // RINEX 模式
        std::cout << "[Init] Scanning Base Station RINEX Header: " << base_file << std::endl;

        double rinex_pos[3] = { 0 };

        // 调用我们刚才写好的静态函数
        if (Oem7Decoder::readRinexHeaderCoords(base_file, rinex_pos)) {
            base_x = rinex_pos[0];
            base_y = rinex_pos[1];
            base_z = rinex_pos[2];

            // 打印读取到的信息
            double base_blh[3] = { 0 };
            simple_ecef2pos(rinex_pos, base_blh);

            std::cout << "----------------------------------------------------" << std::endl;
            std::cout << "SUCCESS: Read Base Coordinates from Header!" << std::endl;
            std::cout << "  XYZ: " << std::fixed << std::setprecision(4)
                << base_x << ", " << base_y << ", " << base_z << std::endl;
            std::cout << "  BLH: " << std::fixed << std::setprecision(8)
                << base_blh[0] << ", " << base_blh[1] << ", "
                << std::setprecision(4) << base_blh[2] << std::endl;
            std::cout << "----------------------------------------------------" << std::endl;
        }
        else {
            std::cerr << "[CRITICAL ERROR] Could not find 'APPROX POSITION XYZ' in base file!" << std::endl;
            std::cerr << "Please check if the file exists or if the header is valid." << std::endl;
            return -1; // 强制退出，防止计算错误
        }

    }
    else {
        // OEM7 模式 (保持你原有的逻辑)
        // 假设这里是你的二进制数据基准
        base_x = -2267808.6227;
        base_y = 5009324.7699;
        base_z = 3221290.0000;
    }

    // --- 2. 设置解码器 ---
    Oem7Decoder decoder(rover_file);
    decoder.setOutputFile(output_filename);

    // 将读取到的真实基站坐标传递给解码器
    // 注意：这里的 ref_x/y/z 用于计算误差，现在它们等于真实的基站坐标
    // 如果你在做零基线测试，Rover真值 = Base真值
    decoder.setBaseStationCoords(base_x, base_y, base_z);
    decoder.setReferenceCoordinates(base_x, base_y, base_z);

    // --- 3. 开始处理 ---
    std::cout << "[Process] Starting Data Processing..." << std::endl;

    if (DATA_FORMAT == 0) {
        decoder.loadBaseStationLog(base_file); // 二进制模式加载基站
        decoder.processLogFile();
    }
    else {
        // RINEX 模式: 传入 Rover, Nav, Base 文件路径
        decoder.processRinexData(rover_file, nav_file, base_file);
    }

    std::cout << "[Process] Done. Results saved to " << output_filename << std::endl;
    return 0;
}