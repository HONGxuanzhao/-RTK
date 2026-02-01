#include "spp.h"
#include "DECODE.h"
#include "satpos.h"
#include <iostream>
#include <vector>
#include <cmath>
#include <cstring>


// ==========================================================
// 矩阵运算辅助函数 (无变化)
// ==========================================================
int matrix_inv(int n, const double* a, double* inv_a)
{
    std::vector<double> temp_a(a, a + n * n);
    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < n; j++)
        {
            inv_a[i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int k = 0; k < n; k++) {
        double max_val = 0.0;
        int max_row = k;
        for (int i = k; i < n; i++) {
            if (fabs(temp_a[i * n + k]) > max_val) {
                max_val = fabs(temp_a[i * n + k]);
                max_row = i;
            }
        }
        if (max_row != k) {
            for (int j = 0; j < n; j++) {
                std::swap(temp_a[k * n + j], temp_a[max_row * n + j]);
                std::swap(inv_a[k * n + j], inv_a[max_row * n + j]);
            }
        }
        if (fabs(temp_a[k * n + k]) < 1e-12) return -1;
        double pivot = temp_a[k * n + k];
        for (int j = 0; j < n; j++) {
            temp_a[k * n + j] /= pivot;
            inv_a[k * n + j] /= pivot;
        }
        for (int i = 0; i < n; i++) {
            if (i != k) {
                double factor = temp_a[i * n + k];
                for (int j = 0; j < n; j++) {
                    temp_a[i * n + j] -= factor * temp_a[k * n + j];
                    inv_a[i * n + j] -= factor * inv_a[k * n + j];
                }
            }
        }
    }
    return 0;
}
void matrix_transpose(int m, int n, const double* a, double* at) {
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            at[j * m + i] = a[i * n + j];
        }
    }
}
void matrix_multiply(int m, int n, int p, const double* a, const double* b, double* c) {
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < p; j++) {
            c[i * p + j] = 0.0;
            for (int k = 0; k < n; k++) {
                c[i * p + j] += a[i * n + k] * b[k * p + j];
            }
        }
    }
}


// --- MODIFIED ---
// 整个函数被重构，分为"定位"和"测速"两个阶段
// *** 并且在卫星位置计算后加入了地球自转改正 ***
bool perform_spp(const EpochObservation& obs_data,
    const std::map<int, Ephemeris>& gps_eph,
    const std::map<int, Ephemeris>& bds_eph,
    PositionSolution& solution)
{
    // ======================================================================
    //                           第一阶段: SPP 定位
    // ======================================================================
    double approx_pos[3] = { solution.x, solution.y, solution.z };
    double approx_clk[2] = { solution.clk_gps / C_LIGHT, 0.0 };
    std::cout << "[Debug] SPP 迭代初始坐标: X=" << approx_pos[0]
        << ", Y=" << approx_pos[1]
        << ", Z=" << approx_pos[2] << std::endl;
    int iteration = 0;
    const int max_iterations = 10;
    const double convergence_threshold = 1e-4;

    std::vector<double> B, w;
    std::vector<bool> is_gps_vec;
    std::vector<SatPosition> valid_sat_pos; // 存储有效卫星的位置，供测速阶段使用
    std::vector<const SatelliteObservation*> valid_sat_obs; // 存储有效卫星的观测数据指针
    bool position_ok = false;
    int num_params = 0;

    while (iteration++ < max_iterations)
    {
        B.clear(); w.clear(); is_gps_vec.clear();
        valid_sat_pos.clear(); valid_sat_obs.clear();
        int gps_sat_count = 0;
        int bds_sat_count = 0;

        for (const auto& sat_obs : obs_data.satellites) {
            double p_if = 0.0;
            double f1 = 0.0, f2 = 0.0;
            double p1 = 0.0, p2 = 0.0;
            bool is_gps = (sat_obs.system == "GPS");

            if (is_gps) {
                if (sat_obs.pseudoranges.count(SignalType::GPS_L1) && sat_obs.pseudoranges.count(SignalType::GPS_L2)) {
                    f1 = FREQ_GPS_L1; f2 = FREQ_GPS_L2;
                    p1 = sat_obs.pseudoranges.at(SignalType::GPS_L1);
                    p2 = sat_obs.pseudoranges.at(SignalType::GPS_L2);
                }
            }
            else {
                if (sat_obs.pseudoranges.count(SignalType::BDS_B1) && sat_obs.pseudoranges.count(SignalType::BDS_B2)) {
                    f1 = FREQ_BDS_B1; f2 = FREQ_BDS_B2;
                    p1 = sat_obs.pseudoranges.at(SignalType::BDS_B1);
                    p2 = sat_obs.pseudoranges.at(SignalType::BDS_B2);
                }
            }
            if (f1 == 0.0) continue;

            double f1_sq = f1 * f1;
            double f2_sq = f2 * f2;
            p_if = (f1_sq * p1 - f2_sq * p2) / (f1_sq - f2_sq);

            SatPosition sat_pos;
            sat_pos.is_valid = false;

            if (is_gps) {
                auto it = gps_eph.find(sat_obs.prn);
                if (it != gps_eph.end()) sat_pos = calculate_gps_position(it->second, obs_data.sow, p_if);
            }
            else {
                auto it = bds_eph.find(sat_obs.prn);
                if (it != bds_eph.end()) sat_pos = calculate_bds_position(it->second, obs_data.sow, p_if);
            }

            if (!sat_pos.is_valid) continue;

            // =========================================================================
            // --- 新增: 地球自转效应改正 (Sagnac Effect Correction) ---
            // =========================================================================
            // 1. 估算信号传播时间
            double travel_time = p_if / C_LIGHT;

            // 2. 获取对应卫星系统的地球自转角速度
            double omega_e = (is_gps) ? OMEGA_GPS : OMEGA_BDS;

            // 3. 计算地球自转角度
            double rotation_angle = omega_e * travel_time;

            // 4. 对卫星位置进行旋转改正
            double original_x = sat_pos.x;
            double original_y = sat_pos.y;
            sat_pos.x = original_x * cos(rotation_angle) + original_y * sin(rotation_angle);
            sat_pos.y = -original_x * sin(rotation_angle) + original_y * cos(rotation_angle);

            // 5. 对卫星速度也进行同样的旋转改正，用于后续的速度解算
            double original_vx = sat_pos.vx;
            double original_vy = sat_pos.vy;
            sat_pos.vx = original_vx * cos(rotation_angle) + original_vy * sin(rotation_angle);
            sat_pos.vy = -original_vx * sin(rotation_angle) + original_vy * cos(rotation_angle);
            // Z 坐标和速度分量不受绕Z轴旋转的影响
            // =========================================================================
            // ---                 地球自转改正结束                 ---
            // =========================================================================


            double dx = sat_pos.x - approx_pos[0];
            double dy = sat_pos.y - approx_pos[1];
            double dz = sat_pos.z - approx_pos[2];
            double geom_dist = sqrt(dx * dx + dy * dy + dz * dz);

            double w_val = p_if - (geom_dist - C_LIGHT * sat_pos.clock_bias);
            w_val -= approx_clk[0] * C_LIGHT;
            if (!is_gps) w_val -= approx_clk[1] * C_LIGHT;

            B.push_back(-dx / geom_dist);
            B.push_back(-dy / geom_dist);
            B.push_back(-dz / geom_dist);
            w.push_back(w_val);
            is_gps_vec.push_back(is_gps);
            valid_sat_pos.push_back(sat_pos); // 保存卫星结果
            valid_sat_obs.push_back(&sat_obs); // 保存观测数据指针
            if (is_gps) gps_sat_count++; else bds_sat_count++;
        }

        int total_sats = gps_sat_count + bds_sat_count;
        if (total_sats < 4) return false;

        bool has_gps = (gps_sat_count > 0);
        bool has_bds = (bds_sat_count > 0);
        num_params = 3;
        if (has_gps || has_bds) num_params++;
        if (has_gps && has_bds) num_params++;
        if (total_sats < num_params) return false;

        std::vector<double> B_full(total_sats * num_params, 0.0);
        for (size_t i = 0; i < w.size(); ++i) {
            B_full[i * num_params + 0] = B[i * 3 + 0];
            B_full[i * num_params + 1] = B[i * 3 + 1];
            B_full[i * num_params + 2] = B[i * 3 + 2];
            B_full[i * num_params + 3] = 1.0;
            if (has_gps && has_bds && !is_gps_vec[i]) {
                B_full[i * num_params + 4] = 1.0;
            }
        }

        std::vector<double> BT(num_params * total_sats);
        matrix_transpose(total_sats, num_params, B_full.data(), BT.data());
        std::vector<double> N(num_params * num_params);
        matrix_multiply(num_params, total_sats, num_params, BT.data(), B_full.data(), N.data());
        std::vector<double> N_inv(num_params * num_params);
        if (matrix_inv(num_params, N.data(), N_inv.data()) != 0) return false;
        std::vector<double> BTw(num_params);
        matrix_multiply(num_params, total_sats, 1, BT.data(), w.data(), BTw.data());
        std::vector<double> x_hat(num_params);
        matrix_multiply(num_params, num_params, 1, N_inv.data(), BTw.data(), x_hat.data());

        approx_pos[0] += x_hat[0];
        approx_pos[1] += x_hat[1];
        approx_pos[2] += x_hat[2];
        approx_clk[0] += x_hat[3] / C_LIGHT;
        if (has_gps && has_bds) {
            approx_clk[1] += x_hat[4] / C_LIGHT;
        }

        if (sqrt(x_hat[0] * x_hat[0] + x_hat[1] * x_hat[1] + x_hat[2] * x_hat[2]) < convergence_threshold) {
            solution.week = obs_data.week;
            solution.sow = obs_data.sow;
            solution.x = approx_pos[0];
            solution.y = approx_pos[1];
            solution.z = approx_pos[2];
            solution.clk_gps = approx_clk[0] * C_LIGHT;
            solution.clk_bds = approx_clk[1] * C_LIGHT;
            solution.num_sats = total_sats;
            solution.pdop = sqrt(fabs(N_inv[0]) + fabs(N_inv[num_params + 1]) + fabs(N_inv[2 * num_params + 2]));
            position_ok = true;
            break;
        }
    }

    if (!position_ok) return false;

    // ======================================================================
    //                           第二阶段: 速度解算
    // ======================================================================
    // 至少需要4颗卫星进行速度解算
    if (valid_sat_pos.size() < 4) return true; // 定位成功，但无法测速

    std::vector<double> B_vel, w_vel;
    int vel_sat_count = 0;

    for (size_t i = 0; i < valid_sat_pos.size(); ++i) {
        const auto& sat_pos = valid_sat_pos[i];
        const auto& sat_obs = *valid_sat_obs[i];

        // 优先使用L1/B1频段的多普勒值
        double doppler = 0.0;
        double lambda = 0.0;
        if (sat_obs.system == "GPS" && sat_obs.dopplers.count(SignalType::GPS_L1))
        {
            doppler = sat_obs.dopplers.at(SignalType::GPS_L1);
            lambda = C_LIGHT / FREQ_GPS_L1;
        }
        else if (sat_obs.system == "BDS" && sat_obs.dopplers.count(SignalType::BDS_B1))
        {
            doppler = sat_obs.dopplers.at(SignalType::BDS_B1);
            lambda = C_LIGHT / FREQ_BDS_B1;
        }

        if (lambda == 0.0) continue;

        // 计算卫星-接收机单位方向矢量 e
        double dx = sat_pos.x - solution.x;
        double dy = sat_pos.y - solution.y;
        double dz = sat_pos.z - solution.z;
        double geom_dist = sqrt(dx * dx + dy * dy + dz * dz);
        double ex = dx / geom_dist;
        double ey = dy / geom_dist;
        double ez = dz / geom_dist;

        // 计算 w 向量 (观测值 - 计算值)
        // 观测值是多普勒转换的距离率，注意符号，Novatel多普勒为正表示远离
        double observed_range_rate = -doppler * lambda;
        // 计算值是卫星的投影速度 + 卫星钟速
        double computed_range_rate = ex * sat_pos.vx + ey * sat_pos.vy + ez * sat_pos.vz - C_LIGHT * sat_pos.clock_drift;
        w_vel.push_back(observed_range_rate - computed_range_rate);

        // 填充 B 矩阵
        B_vel.push_back(-ex);
        B_vel.push_back(-ey);
        B_vel.push_back(-ez);
        B_vel.push_back(1.0);
        vel_sat_count++;
    }

    if (vel_sat_count < 4) return true; // 有效卫星不足4颗，无法测速

    // 最小二乘求解速度和钟速
    int vel_params = 4; // vx, vy, vz, clk_drift
    std::vector<double> B_vel_full(B_vel);
    std::vector<double> BT_vel(vel_params * vel_sat_count);
    matrix_transpose(vel_sat_count, vel_params, B_vel_full.data(), BT_vel.data());
    std::vector<double> N_vel(vel_params * vel_params);
    matrix_multiply(vel_params, vel_sat_count, vel_params, BT_vel.data(), B_vel_full.data(), N_vel.data());
    std::vector<double> N_vel_inv(vel_params * vel_params);
    if (matrix_inv(vel_params, N_vel.data(), N_vel_inv.data()) != 0) return true;
    std::vector<double> BTw_vel(vel_params);
    matrix_multiply(vel_params, vel_sat_count, 1, BT_vel.data(), w_vel.data(), BTw_vel.data());
    std::vector<double> x_hat_vel(vel_params);
    matrix_multiply(vel_params, vel_params, 1, N_vel_inv.data(), BTw_vel.data(), x_hat_vel.data());

    // 更新 solution 结构体
    solution.vx = x_hat_vel[0];
    solution.vy = x_hat_vel[1];
    solution.vz = x_hat_vel[2];
    solution.clock_drift = x_hat_vel[3];

    return true;
}


// ==========================================================
// 坐标转换与误差计算函数 (无变化)
// ==========================================================
void ecef2pos(const double* r, double* pos) {
    double x = r[0], y = r[1], z = r[2];
    double p = sqrt(x * x + y * y);
    double lat, lon, h;
    lon = atan2(y, x);
    lat = atan2(z, p);
    h = 0.0;
    double N = WGS84_A;
    for (int i = 0; i < 5; i++) {
        N = WGS84_A / sqrt(1.0 - WGS84_E2 * sin(lat) * sin(lat));
        h = p / cos(lat) - N;
        lat = atan2(z, p * (1.0 - WGS84_E2 * N / (N + h)));
    }
    pos[0] = lat; pos[1] = lon; pos[2] = h;
}
void pos2ecef(double lat, double lon, double h, double* r) {
    double sin_lat = sin(lat), cos_lat = cos(lat);
    double sin_lon = sin(lon), cos_lon = cos(lon);
    double N = WGS84_A / sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat);
    r[0] = (N + h) * cos_lat * cos_lon;
    r[1] = (N + h) * cos_lat * sin_lon;
    r[2] = (N * (1.0 - WGS84_E2) + h) * sin_lat;
}
void ecef2enu(const double* pos, const double* dr, double* e) {
    double lat = pos[0];
    double lon = pos[1];
    double sin_lat = sin(lat), cos_lat = cos(lat);
    double sin_lon = sin(lon), cos_lon = cos(lon);
    e[0] = -sin_lon * dr[0] + cos_lon * dr[1];
    e[1] = -sin_lat * cos_lon * dr[0] - sin_lat * sin_lon * dr[1] + cos_lat * dr[2];
    e[2] = cos_lat * cos_lon * dr[0] + cos_lat * sin_lon * dr[1] + sin_lat * dr[2];
}
ENUError calculate_enu_error(const ReferencePosition& ref, const PositionSolution& sol) {
    ENUError error;
    if (!ref.is_available) return error;
    double dr[3] = { sol.x - ref.xyz[0], sol.y - ref.xyz[1], sol.z - ref.xyz[2] };
    double enu[3];
    ecef2enu(ref.blh, dr, enu);
    error.e = enu[0]; error.n = enu[1]; error.u = enu[2];
    return error;
}