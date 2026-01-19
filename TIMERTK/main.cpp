#include "DECODE.h"
#include <iostream>

int main() {
    // 1: 零基线
    // 2: 短基线
    const int SCENARIO_SELECT = 1;
    const double BASE_X = -2267808.6227;
    const double BASE_Y = 5009324.7699;
    const double BASE_Z = 3221016.8928;
    std::string base_ip, rover_ip;
    int base_port = 0, rover_port = 0;
    double ref_x = 0, ref_y = 0, ref_z = 0;
    // 创建解码器
    Oem7Decoder decoder("NetworkStream");
    
    decoder.setBaseStationCoords(BASE_X, BASE_Y, BASE_Z);

    if (SCENARIO_SELECT == 1) {
        decoder.setOutputFile("network_solution00.txt");
        std::cout << "=== 场景1: 测绘学院楼顶零基线 (网络) ===" << std::endl;
        
        std::string common_ip = "8.148.22.229";
        base_ip = common_ip;    base_port = 5002;
        rover_ip = common_ip;   rover_port = 7002;
        // 零基线：真值即为基站坐标
        ref_x = BASE_X; ref_y = BASE_Y; ref_z = BASE_Z;
    }
    else if (SCENARIO_SELECT == 2) {
        decoder.setOutputFile("network_solution1.txt");
        std::cout << "=== 场景2: 武大工学部短基线 (网络) ===" << std::endl;
        // 流动站 IP: 47.114.134.129, 端口: 7190
        rover_ip = "47.114.134.129"; rover_port = 7190;
        // 基站 IP: 8.148.22.229, 端口: 5002
        base_ip = "8.148.22.229"; base_port = 5002;
        const double vec_x = 474.2940;   
        const double vec_y = -674.9475;  
        const double vec_z = 1358.2687;  
        ref_x = BASE_X + vec_x;
        ref_y = BASE_Y + vec_y;
        ref_z = BASE_Z + vec_z;
        std::cout << "基线向量模长: " << std::sqrt(vec_x * vec_x + vec_y * vec_y + vec_z * vec_z) << " m" << std::endl;
    }
    decoder.setReferenceCoordinates(ref_x, ref_y, ref_z);
    decoder.runNetworkMode(rover_ip, rover_port, base_ip, base_port);
    return 0;
}