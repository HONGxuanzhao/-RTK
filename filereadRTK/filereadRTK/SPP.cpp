#include "SPP.h"
#include "DECODE.h"
#include "satpos.h"
#include <iostream>
#include <vector>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <algorithm> 

// ===========================================
// --- 矩阵运算辅助函数 (供外部 RTK.cpp 调用) ---
// ===========================================

int matrix_inv(int n, const double* a, double* inv_a)
{
    std::vector<double> temp_a(a, a + n * n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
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
            double sum = 0.0;
            for (int k = 0; k < n; k++) {
                sum += a[i * n + k] * b[k * p + j];
            }
            c[i * p + j] = sum;
        }
    }
}

static double calculate_residual_rms(const std::vector<double>& residuals) {
    if (residuals.empty()) return 0.0;
    double sum_sq = 0.0;
    for (double r : residuals) {
        sum_sq += r * r;
    }
    return std::sqrt(sum_sq / residuals.size());
}

static double geodist(const double* rs, const double* rr, double* e)
{
    double r;
    double dx = rs[0] - rr[0];
    double dy = rs[1] - rr[1];
    double dz = rs[2] - rr[2];
    if (dx * dx + dy * dy + dz * dz < 1E-20) return -1.0;
    e[0] = dx; e[1] = dy; e[2] = dz;
    r = std::sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
    for (int i = 0; i < 3; i++) e[i] /= r;
    return r;
}

static void satazel(const double* pos, const double* e, double* azel)
{
    double enu[3];
    double sin_lat = sin(pos[0]), cos_lat = cos(pos[0]);
    double sin_lon = sin(pos[1]), cos_lon = cos(pos[1]);
    enu[0] = -sin_lon * e[0] + cos_lon * e[1];
    enu[1] = -sin_lat * cos_lon * e[0] - sin_lat * sin_lon * e[1] + cos_lat * e[2];
    enu[2] = cos_lat * cos_lon * e[0] + cos_lat * sin_lon * e[1] + sin_lat * e[2];
    double az = atan2(enu[0], enu[1]);
    if (az < 0.0) az += 2.0 * PI;
    double el = asin(enu[2] / std::sqrt(enu[0] * enu[0] + enu[1] * enu[1] + enu[2] * enu[2]));
    azel[0] = az; azel[1] = el;
}

static double trop_model_saastamoinen(const double* pos, const double* azel, double humi = 0.7)
{
    const double temp0 = 15.0;
    double el = azel[1];
    double h = pos[2];
    if (h < -100.0 || h > 10000.0 || el <= 0) return 0.0;
    double p = 1013.25 * pow(1.0 - 2.2557e-5 * h, 5.2568);
    double T = 273.15 + temp0 - 0.0065 * h;
    double e = 6.108 * humi * exp((17.15 * temp0 - 0.0065 * h) / (234.5 + temp0 - 0.0065 * h));
    double trph_zenith = 0.0022768 * p / (1.0 - 0.00266 * cos(2.0 * pos[0]) - 0.00028 * h * 1e-3);
    double trpw_zenith = 0.002277 * (1255.0 / T + 0.05) * e;
    if (el < 3.0 * PI / 180.0) el = 3.0 * PI / 180.0;
    double map_func = 1.0 / std::sin(el);
    return (trph_zenith + trpw_zenith) * map_func;
}

/**
 * @brief 基于残差的异常卫星检测（简单的 RAIM 机制）
 * @param w 残差向量
 * @param threshold_factor 剔除阈值因子 (例如 3.0 * RMS)
 * @return 标记哪些卫星是好的 (true = good)
 */
static std::vector<bool> identify_outlier_sats(const std::vector<double>& w, double threshold_factor) {
    size_t n = w.size();
    std::vector<bool> is_good(n, true);

    const size_t MIN_SATS = 5; // 至少保留5颗星进行解算
    if (n < MIN_SATS) return is_good;

    double rms = calculate_residual_rms(w);
    // 如果 RMS 已经很小，说明拟合很好，不需要剔除
    if (rms < 3.0) return is_good;

    std::vector<size_t> outlier_indices;
    double max_res = 0.0;
    int max_idx = -1;

    // 寻找最大残差
    for (size_t i = 0; i < n; i++) {
        if (std::fabs(w[i]) > max_res) {
            max_res = std::fabs(w[i]);
            max_idx = i;
        }
    }

    // 如果最大残差显著大于 RMS，则剔除该卫星
    if (max_idx != -1 && max_res > threshold_factor * rms) {
        is_good[max_idx] = false;
        // std::cout << "[SPP] Outlier removed, Index: " << max_idx << " Residual: " << max_res << std::endl;
    }

    return is_good;
}

// ===========================================
// --- SPP 主函数 ---
// ===========================================

bool perform_spp(const EpochObservation& obs_data,
    const std::map<int, Ephemeris>& gps_eph,
    const std::map<int, Ephemeris>& bds_eph,
    PositionSolution& solution)
{
    // 初始值
    double approx_pos[3] = { solution.x, solution.y, solution.z };
    double approx_clk_s[2] = { solution.clk_gps / C_LIGHT, solution.clk_bds / C_LIGHT };

    // 冷启动检测
    bool cold_start = false;
    if (std::fabs(approx_pos[0]) < 1.0 && std::fabs(approx_pos[1]) < 1.0 && std::fabs(approx_pos[2]) < 1.0) {
        approx_pos[0] = 0.0; approx_pos[1] = 0.0; approx_pos[2] = 0.0;
        approx_clk_s[0] = approx_clk_s[1] = 0.0;
        cold_start = true;
    }

    int iteration = 0;
    const int max_iterations = 10;
    const double convergence_threshold = 1e-4;
    const double el_mask = 10.0 * PI / 180.0;  // 10度截止角

    std::vector<double> B, w;
    std::vector<bool> is_gps_vec;
    std::vector<SatPosition> valid_sat_pos;
    std::vector<const SatelliteObservation*> valid_sat_obs;

    // 粗差剔除控制变量
    std::vector<SatelliteObservation> current_sats = obs_data.satellites;
    std::vector<bool> sat_is_good;
    bool raim_performed = false;
    bool position_ok = false;
    int num_params = 0;
    std::vector<double> N_inv_final; // 存储最终的协方差矩阵用于 PDOP 计算

    // --- 迭代最小二乘循环 ---
    while (iteration++ < max_iterations)
    {
        B.clear(); w.clear(); is_gps_vec.clear();
        valid_sat_pos.clear(); valid_sat_obs.clear();
        int gps_sat_count = 0;
        int bds_sat_count = 0;

        double pos_llh[3] = { 0 };
        bool valid_pos_for_filter = (std::fabs(approx_pos[0]) > 100.0);
        if (valid_pos_for_filter) {
            ecef2pos(approx_pos, pos_llh);
        }

        for (const auto& sat_obs : current_sats) {
            if (sat_obs.system == "BDS") {
                if ((sat_obs.prn >= 1 && sat_obs.prn <= 5) || (sat_obs.prn >= 59 && sat_obs.prn <= 63)) {
                    continue;
                }
            }
            double p_if = 0.0;
            double p1 = 0.0;
            bool is_gps = (sat_obs.system == "GPS");

            // 简单的单频处理逻辑，优先 L1/B1
            if (is_gps) {
                if (sat_obs.pseudoranges.count(SignalType::GPS_L1)) {
                    p1 = sat_obs.pseudoranges.at(SignalType::GPS_L1);
                    p_if = p1;
                }
            }
            else {
                if (sat_obs.pseudoranges.count(SignalType::BDS_B1)) {
                    p1 = sat_obs.pseudoranges.at(SignalType::BDS_B1);
                    p_if = p1;
                }
            }
            if (p_if == 0.0) continue;

            // 卫星位置计算
            SatPosition sat_pos = { 0 };
            if (is_gps) {
                auto it = gps_eph.find(sat_obs.prn);
                if (it != gps_eph.end()) sat_pos = calculate_gps_position(it->second, obs_data.sow, p_if);
            }
            else {
                auto it = bds_eph.find(sat_obs.prn);
                if (it != bds_eph.end()) sat_pos = calculate_bds_position(it->second, obs_data.sow, p_if);
            }

            if (!sat_pos.is_valid) continue;

            // 地球自转改正
            double travel_time = p_if / C_LIGHT;
            double omega_e = (is_gps) ? OMEGA_GPS : OMEGA_BDS;
            double rotation_angle = omega_e * travel_time;
            double original_x = sat_pos.x;
            double original_y = sat_pos.y;
            sat_pos.x = original_x * cos(rotation_angle) + original_y * sin(rotation_angle);
            sat_pos.y = -original_x * sin(rotation_angle) + original_y * cos(rotation_angle);

            // 几何距离与设计矩阵
            double e_vec[3];
            double sat_xyz[3] = { sat_pos.x, sat_pos.y, sat_pos.z };
            double r = geodist(sat_xyz, approx_pos, e_vec);
            if (r <= 0.0) continue;

            double trop_delay = 0.0;
            double azel[2] = { 0.0, 0.0 };

            // 高度角过滤与对流层改正
            if (valid_pos_for_filter) {
                satazel(pos_llh, e_vec, azel);
                if (azel[1] < el_mask) continue;
                trop_delay = trop_model_saastamoinen(pos_llh, azel);
            }

            // 计算残差: L = Obs - (Rho + Clk_sat + Trop) - Clk_rcv
            double w_val = p_if - (r - C_LIGHT * sat_pos.clock_bias) - trop_delay;
            w_val -= approx_clk_s[0] * C_LIGHT;
            if (!is_gps) w_val -= approx_clk_s[1] * C_LIGHT;

            B.push_back(-e_vec[0]); B.push_back(-e_vec[1]); B.push_back(-e_vec[2]);
            w.push_back(w_val);
            is_gps_vec.push_back(is_gps);
            valid_sat_pos.push_back(sat_pos);
            valid_sat_obs.push_back(&sat_obs);

            if (is_gps) gps_sat_count++; else bds_sat_count++;
        }

        int total_sats = gps_sat_count + bds_sat_count;
        bool has_gps = (gps_sat_count > 0);
        bool has_bds = (bds_sat_count > 0);

        // 参数个数检测
        num_params = 3;
        if (has_gps || has_bds) num_params++;
        if (has_gps && has_bds) num_params++;

        if (total_sats < num_params) return false;

        // --- 粗差剔除 (RAIM) ---
        // 仅在非冷启动、卫星数足够且未执行过时进行
        if (valid_pos_for_filter && !raim_performed && iteration > 1 && total_sats > num_params + 2) {
            sat_is_good = identify_outlier_sats(w, 3.0); // 3倍 RMS 阈值

            int removed_count = 0;
            std::vector<SatelliteObservation> clean_sats;
            for (size_t i = 0; i < sat_is_good.size(); ++i) {
                if (sat_is_good[i]) {
                    clean_sats.push_back(*valid_sat_obs[i]);
                }
                else {
                    removed_count++;
                }
            }

            if (removed_count > 0) {
                current_sats = clean_sats; // 更新卫星列表
                iteration = 0;             // 重置迭代计数
                raim_performed = true;     // 标记已执行
                continue;                  // 重新开始循环
            }
        }

        // 构建完整设计矩阵
        std::vector<double> B_full(total_sats * num_params, 0.0);
        for (size_t i = 0; i < w.size(); ++i) {
            B_full[i * num_params + 0] = B[i * 3 + 0];
            B_full[i * num_params + 1] = B[i * 3 + 1];
            B_full[i * num_params + 2] = B[i * 3 + 2];
            B_full[i * num_params + 3] = 1.0; // GPS Clock
            if (has_gps && has_bds && !is_gps_vec[i]) {
                B_full[i * num_params + 4] = 1.0; // BDS-GPS Clock Difference
            }
        }

        // 最小二乘求解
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

        double correction_magnitude = std::sqrt(x_hat[0] * x_hat[0] + x_hat[1] * x_hat[1] + x_hat[2] * x_hat[2]);

        // 更新状态
        approx_pos[0] += x_hat[0];
        approx_pos[1] += x_hat[1];
        approx_pos[2] += x_hat[2];
        approx_clk_s[0] += x_hat[3] / C_LIGHT;
        if (has_gps && has_bds) {
            approx_clk_s[1] += x_hat[4] / C_LIGHT;
        }

        if (correction_magnitude < convergence_threshold) {
            solution.week = obs_data.week;
            solution.sow = obs_data.sow;
            solution.x = approx_pos[0];
            solution.y = approx_pos[1];
            solution.z = approx_pos[2];
            solution.clk_gps = approx_clk_s[0] * C_LIGHT;
            solution.clk_bds = approx_clk_s[1] * C_LIGHT;
            solution.num_sats = total_sats;

            // 计算 PDOP
            solution.pdop = std::sqrt(N_inv[0] + N_inv[num_params + 1] + N_inv[2 * num_params + 2]);
            position_ok = true;
            N_inv_final = N_inv; // 保存协方差用于精度评估
            break;
        }
    }

    if (!position_ok) return false;

    // ===========================================
    // --- 速度估计 (使用多普勒观测) ---
    // ===========================================
    // 只有在卫星数足够且定位成功时才进行

    if (valid_sat_pos.size() >= 4) {
        std::vector<double> B_vel, w_vel;
        int vel_sat_count = 0;
        int vel_params = 4; // Vx, Vy, Vz, Drift

        for (size_t i = 0; i < valid_sat_pos.size(); ++i) {
            const auto& sat_pos = valid_sat_pos[i];
            const auto& sat_obs = *valid_sat_obs[i];

            double doppler = 0.0;
            double lambda = 0.0;

            // 优先使用 L1/B1 多普勒
            if (sat_obs.system == "GPS" && sat_obs.dopplers.count(SignalType::GPS_L1)) {
                doppler = sat_obs.dopplers.at(SignalType::GPS_L1);
                lambda = C_LIGHT / FREQ_GPS_L1;
            }
            else if (sat_obs.system == "BDS" && sat_obs.dopplers.count(SignalType::BDS_B1)) {
                doppler = sat_obs.dopplers.at(SignalType::BDS_B1);
                lambda = C_LIGHT / FREQ_BDS_B1;
            }

            if (lambda == 0.0) continue;

            // 视线向量单位化
            double dx = sat_pos.x - solution.x;
            double dy = sat_pos.y - solution.y;
            double dz = sat_pos.z - solution.z;
            double dist = std::sqrt(dx * dx + dy * dy + dz * dz);

            double ex = dx / dist;
            double ey = dy / dist;
            double ez = dz / dist;

            // 观测方程: -lambda * D = e * (Vs - Vr) + clk_drift
            // 移项: -lambda * D - e * Vs = -e * Vr + clk_drift
            // Vr 系数为 -e, clk_drift 系数为 1
            // 残差 l = -lambda * D - (e * Vs) - (C * dts_drift) 
            // 注意: sat_pos.clock_drift 单位是 s/s, 需乘 C 变成 m/s

            double obs_range_rate = -doppler * lambda;
            double sat_range_rate = ex * sat_pos.vx + ey * sat_pos.vy + ez * sat_pos.vz;
            double sat_clk_drift_rate = C_LIGHT * sat_pos.clock_drift;

            // w = obs - computed
            // computed = range_rate_geo + rx_clk_drift - sat_clk_drift
            // 这里我们解算的是 rx_clk_drift，所以放到方程左边

            double val = obs_range_rate - (sat_range_rate - sat_clk_drift_rate);

            // B * x = w
            // x = [Vx, Vy, Vz, dt_drift]
            // range_rate = (Vs - Vr) * e
            // Vr 的系数是 -e

            B_vel.push_back(-ex);
            B_vel.push_back(-ey);
            B_vel.push_back(-ez);
            B_vel.push_back(1.0);
            w_vel.push_back(val);

            vel_sat_count++;
        }

        if (vel_sat_count >= vel_params) {
            std::vector<double> BT_vel(vel_params * vel_sat_count);
            matrix_transpose(vel_sat_count, vel_params, B_vel.data(), BT_vel.data());

            std::vector<double> N_vel(vel_params * vel_params);
            matrix_multiply(vel_params, vel_sat_count, vel_params, BT_vel.data(), B_vel.data(), N_vel.data());

            std::vector<double> N_vel_inv(vel_params * vel_params);
            if (matrix_inv(vel_params, N_vel.data(), N_vel_inv.data()) == 0) {
                std::vector<double> BTw_vel(vel_params);
                matrix_multiply(vel_params, vel_sat_count, 1, BT_vel.data(), w_vel.data(), BTw_vel.data());

                std::vector<double> x_vel(vel_params);
                matrix_multiply(vel_params, vel_params, 1, N_vel_inv.data(), BTw_vel.data(), x_vel.data());

                solution.vx = x_vel[0];
                solution.vy = x_vel[1];
                solution.vz = x_vel[2];
                solution.clock_drift = x_vel[3];
            }
        }
    }

    return true;
}

void ecef2pos(const double* r, double* pos) {
    double x = r[0], y = r[1], z = r[2];
    double p = std::sqrt(x * x + y * y);
    double lat, lon, h;
    lon = std::atan2(y, x);
    lat = std::atan2(z, p);
    h = 0.0;
    double N;
    for (int i = 0; i < 5; i++) {
        N = WGS84_A / std::sqrt(1.0 - WGS84_E2 * std::sin(lat) * std::sin(lat));
        h = p / std::cos(lat) - N;
        lat = std::atan2(z, p * (1.0 - WGS84_E2 * N / (N + h)));
    }
    pos[0] = lat; pos[1] = lon; pos[2] = h;
}

void pos2ecef(double lat, double lon, double h, double* r) {
    double sin_lat = std::sin(lat), cos_lat = std::cos(lat);
    double sin_lon = std::sin(lon), cos_lon = std::cos(lon);
    double N = WGS84_A / std::sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat);
    r[0] = (N + h) * cos_lat * cos_lon;
    r[1] = (N + h) * cos_lat * sin_lon;
    r[2] = (N * (1.0 - WGS84_E2) + h) * sin_lat;
}

void ecef2enu(const double* pos, const double* dr, double* e) {
    double lat = pos[0], lon = pos[1];
    double sin_lat = std::sin(lat), cos_lat = std::cos(lat);
    double sin_lon = std::sin(lon), cos_lon = std::cos(lon);
    e[0] = -sin_lon * dr[0] + cos_lon * dr[1];
    e[1] = -sin_lat * cos_lon * dr[0] - sin_lat * sin_lon * dr[1] + cos_lat * dr[2];
    e[2] = cos_lat * cos_lon * dr[0] + cos_lat * sin_lon * dr[1] + sin_lat * dr[2];
}

ENUError calculate_enu_error(const ReferencePosition& ref, const PositionSolution& sol) {
    ENUError error = { 0 };
    if (!ref.is_available) return error;
    double dr[3] = { sol.x - ref.xyz[0], sol.y - ref.xyz[1], sol.z - ref.xyz[2] };
    double enu[3];
    ecef2enu(ref.blh, dr, enu);
    error.e = enu[0]; error.n = enu[1]; error.u = enu[2];
    return error;
}