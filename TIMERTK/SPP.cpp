#include "SPP.h"
#include "DECODE.h"
#include "satpos.h"
#include <iostream>
#include <vector>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <algorithm>
// 计算残差均方根误差 (RMS)
static double calculate_residual_rms(const std::vector<double>& residuals) {
    if (residuals.empty()) return 0.0;
    double sum_sq = 0.0;
    for (double r : residuals) {
        sum_sq += r * r;
    }
    return std::sqrt(sum_sq / residuals.size());
}
// 计算几何距离和单位方向向量
// r = sqrt((Xs-Xr)^2 + (Ys-Yr)^2 + (Zs-Zr)^2)
// e = [(Xs-Xr)/r, (Ys-Yr)/r, (Zs-Zr)/r] (视线向量, 用于构建设计矩阵 H)
static double geodist(const double* rs, const double* rr, double* e)
{
    double r;
    double dx = rs[0] - rr[0];
    double dy = rs[1] - rr[1];
    double dz = rs[2] - rr[2];

    if (dx * dx + dy * dy + dz * dz < 1E-20) return -1.0;
    e[0] = dx;
    e[1] = dy;
    e[2] = dz;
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

    azel[0] = az;
    azel[1] = el;
}
// Saastamoinen 对流层延迟模型
// 主要修正信号穿过大气层时的折射延迟
static double trop_model_saastamoinen(const double* pos, const double* azel, double humi = 0.7)
{
    const double temp0 = 15.0;
    double el = azel[1];
    double h = pos[2];

    if (h < -100.0 || h > 10000.0 || el <= 0) return 0.0;

    // 标准大气参数推算
    double p = 1013.25 * pow(1.0 - 2.2557e-5 * h, 5.2568);
    double T = 273.15 + temp0 - 0.0065 * h;
    double e = 6.108 * humi * exp((17.15 * temp0 - 0.0065 * h) / (234.5 + temp0 - 0.0065 * h));

    double trph_zenith = 0.0022768 * p / (1.0 - 0.00266 * cos(2.0 * pos[0]) - 0.00028 * h * 1e-3);
    double trpw_zenith = 0.002277 * (1255.0 / T + 0.05) * e;

    if (el < 3.0 * PI / 180.0) el = 3.0 * PI / 180.0;
    double map_func = 1.0 / std::sin(el);

    return (trph_zenith + trpw_zenith) * map_func;
}
// 通过残差检验剔除粗差卫星
static std::vector<bool> identify_outlier_sats(const std::vector<double>& w,
    const std::vector<bool>& is_gps_vec,
    const std::vector<SatPosition>& valid_sat_pos,
    const std::vector<const SatelliteObservation*>& valid_sat_obs,
    double threshold_factor) {

    size_t n = w.size();
    std::vector<bool> is_good(n, true);

    const size_t MIN_SATS = 4;
    if (n < MIN_SATS) return is_good;

    double rms = calculate_residual_rms(w);
    if (rms < 1e-6) return is_good;

    std::vector<size_t> outlier_indices;
    for (size_t i = 0; i < n; i++) {
        if (std::fabs(w[i]) > threshold_factor * rms) {
            is_good[i] = false;
            outlier_indices.push_back(i);
        }
    }

    size_t good_count = std::count(is_good.begin(), is_good.end(), true);
    if (good_count < MIN_SATS) {
        for (size_t idx : outlier_indices) {
            is_good[idx] = true;
        }
    }
    return is_good;
}

// SPP核心函数
// 求解模型: 伪距观测方程
// P = rho + c * (dt_r - dt_s) + Trop + Iono + Err
// 未知数: x, y, z, dt_r (接收机钟差)
bool perform_spp(const EpochObservation& obs_data,
    const std::map<int, Ephemeris>& gps_eph,
    const std::map<int, Ephemeris>& bds_eph,
    PositionSolution& solution)
{
    // 初始值 (通常为 0 或上一历元位置)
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
    const double convergence_threshold = 1e-4; // 收敛阈值 (m)
    const double el_mask = 15.0 * PI / 180.0;

    std::vector<double> B, w; // B: 设计矩阵, w: 观测残差向量
    std::vector<bool> is_gps_vec;
    std::vector<SatPosition> valid_sat_pos;
    std::vector<const SatelliteObservation*> valid_sat_obs;
    bool position_ok = false;
    int num_params = 0;

    std::vector<SatelliteObservation> current_sats = obs_data.satellites;
    std::vector<bool> sat_is_good;

    // 迭代最小二乘 (Iterative Least Squares)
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
            // 消电离层组合 (Ionosphere-Free Combination)
            // P_IF = (f1^2 * P1 - f2^2 * P2) / (f1^2 - f2^2)
            // 用于消除一阶电离层延迟
            double p_if = 0.0;
            double f1 = 0.0, f2 = 0.0;
            double p1 = 0.0, p2 = 0.0;
            bool is_gps = (sat_obs.system == "GPS");

            if (is_gps) {
                if (sat_obs.pseudoranges.count(SignalType::GPS_L1) &&
                    sat_obs.pseudoranges.count(SignalType::GPS_L2)) {
                    f1 = FREQ_GPS_L1; f2 = FREQ_GPS_L2;
                    p1 = sat_obs.pseudoranges.at(SignalType::GPS_L1);
                    p2 = sat_obs.pseudoranges.at(SignalType::GPS_L2);
                }
            }
            else { // BDS
                if (sat_obs.pseudoranges.count(SignalType::BDS_B1) &&
                    sat_obs.pseudoranges.count(SignalType::BDS_B2)) {
                    f1 = FREQ_BDS_B1; f2 = FREQ_BDS_B2;
                    p1 = sat_obs.pseudoranges.at(SignalType::BDS_B1);
                    p2 = sat_obs.pseudoranges.at(SignalType::BDS_B2);
                }
            }
            if (f1 == 0.0) continue;
            double f1_sq = f1 * f1;
            double f2_sq = f2 * f2;
            p_if = (f1_sq * p1 - f2_sq * p2) / (f1_sq - f2_sq);
            // 计算卫星坐标 (考虑信号发射时刻)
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
            // 地球自转改正 (Sagnac Effect Correction)
            double travel_time = p_if / C_LIGHT;
            double omega_e = (is_gps) ? OMEGA_GPS : OMEGA_BDS;
            double rotation_angle = omega_e * travel_time;
            double original_x = sat_pos.x;
            double original_y = sat_pos.y;
            sat_pos.x = original_x * cos(rotation_angle) + original_y * sin(rotation_angle);
            sat_pos.y = -original_x * sin(rotation_angle) + original_y * cos(rotation_angle);
            // 几何距离 r
            double e_vec[3];
            double sat_xyz[3] = { sat_pos.x, sat_pos.y, sat_pos.z };
            double r = geodist(sat_xyz, approx_pos, e_vec);
            if (r <= 0.0) continue;

            double trop_delay = 0.0;

            double azel[2] = { 0.0, 0.0 };

            if (valid_pos_for_filter) {
                satazel(pos_llh, e_vec, azel);

                if (azel[1] < el_mask) continue;

                trop_delay = trop_model_saastamoinen(pos_llh, azel);
            }

            // 计算验前残差 (Pre-fit Residual) w
            // w = P_obs - (r + c*dt_r - c*dt_s + Trop)
            // 线性化方程: v = H * dx - w
            double w_val = p_if - (r - C_LIGHT * sat_pos.clock_bias) - trop_delay;
            w_val -= approx_clk_s[0] * C_LIGHT; // 减去当前估计的接收机钟差
            if (!is_gps) {
                w_val -= approx_clk_s[1] * C_LIGHT; // 系统间偏差
            }

            // 构建设计矩阵 H (Direction Cosines)
            // H 行: [-e_x, -e_y, -e_z, 1, (1)]
            B.push_back(-e_vec[0]);
            B.push_back(-e_vec[1]);
            B.push_back(-e_vec[2]);
            w.push_back(w_val);
            is_gps_vec.push_back(is_gps);
            valid_sat_pos.push_back(sat_pos);
            valid_sat_obs.push_back(&sat_obs);

            if (is_gps) gps_sat_count++; else bds_sat_count++;
        }

        // 确定参数个数 (3个坐标 + 1个或2个钟差)
        int total_sats = gps_sat_count + bds_sat_count;

        bool has_gps = (gps_sat_count > 0);
        bool has_bds = (bds_sat_count > 0);
        num_params = 3;
        if (has_gps || has_bds) num_params++;
        if (has_gps && has_bds) num_params++;

        if (total_sats < num_params) {
            return false;
        }

        // 简单的抗差逻辑 (Iteration 1 时检查)
        if (valid_pos_for_filter && iteration == 1 && sat_is_good.empty()) {

            sat_is_good = identify_outlier_sats(w, is_gps_vec, valid_sat_pos, valid_sat_obs, 3.0);

            int outlier_count = 0;
            for (bool good : sat_is_good) if (!good) outlier_count++;

            if (outlier_count > 0) {
                std::vector<SatelliteObservation> clean_sats;
                int clean_total = 0;
                for (size_t i = 0; i < w.size(); i++) {
                    if (sat_is_good[i]) {
                        clean_sats.push_back(*valid_sat_obs[i]);
                        clean_total++;
                    }
                }

                if (clean_total >= num_params) {
                    current_sats = clean_sats;
                    iteration = 0;
                    sat_is_good.clear();
                    continue;
                }
            }
        }

        // 组装完整的 H 矩阵 (此处代码用 B_full 表示)
        std::vector<double> B_full(total_sats * num_params, 0.0);
        for (size_t i = 0; i < w.size(); ++i) {
            B_full[i * num_params + 0] = B[i * 3 + 0];
            B_full[i * num_params + 1] = B[i * 3 + 1];
            B_full[i * num_params + 2] = B[i * 3 + 2];

            B_full[i * num_params + 3] = 1.0; // GPS Clock or Common Clock

            if (has_gps && has_bds && !is_gps_vec[i]) {
                B_full[i * num_params + 4] = 1.0; // BDS System Time Bias (ISB)
            }
        }

        // 求解法方程: (H^T H) dx = H^T w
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

        // 更新状态向量
        double correction_magnitude = std::sqrt(x_hat[0] * x_hat[0] + x_hat[1] * x_hat[1] + x_hat[2] * x_hat[2]);

        approx_pos[0] += x_hat[0];
        approx_pos[1] += x_hat[1];
        approx_pos[2] += x_hat[2];
        approx_clk_s[0] += x_hat[3] / C_LIGHT;
        if (has_gps && has_bds) {
            approx_clk_s[1] += x_hat[4] / C_LIGHT;
        }

        // 检查位置增量是否收敛
        if (correction_magnitude < convergence_threshold) {
            solution.week = obs_data.week;
            solution.sow = obs_data.sow;
            solution.x = approx_pos[0];
            solution.y = approx_pos[1];
            solution.z = approx_pos[2];
            solution.clk_gps = approx_clk_s[0] * C_LIGHT;
            solution.clk_bds = approx_clk_s[1] * C_LIGHT;
            solution.num_sats = total_sats;

            solution.pdop = std::sqrt(N_inv[0] + N_inv[num_params + 1] + N_inv[2 * num_params + 2]);
            position_ok = true;
            break;
        }
    }

    if (!position_ok) return false;

    // 速度求解 (Doppler)
    // 方程: D * lambda = e_vec * (v_sat - v_rover) + c * drift
    if (valid_sat_pos.size() < 4) return true;

    std::vector<double> B_vel, w_vel;
    int vel_sat_count = 0;
    int vel_params = 4; // Vx, Vy, Vz, ClockDrift

    for (size_t i = 0; i < valid_sat_pos.size(); ++i) {
        const auto& sat_pos = valid_sat_pos[i];
        const auto& sat_obs = *valid_sat_obs[i];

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

        // 计算单位向量 e
        double dx = sat_pos.x - solution.x;
        double dy = sat_pos.y - solution.y;
        double dz = sat_pos.z - solution.z;
        double geom_dist = std::sqrt(dx * dx + dy * dy + dz * dz);
        double ex = dx / geom_dist;
        double ey = dy / geom_dist;
        double ez = dz / geom_dist;
        double observed_range_rate = -doppler * lambda;
        double computed_range_rate = ex * sat_pos.vx + ey * sat_pos.vy + ez * sat_pos.vz - C_LIGHT * sat_pos.clock_drift;
        // 观测方程: v = H * v_rover - (Obs_rate - Comp_rate)
        w_vel.push_back(observed_range_rate - computed_range_rate);

        B_vel.push_back(-ex);
        B_vel.push_back(-ey);
        B_vel.push_back(-ez);
        B_vel.push_back(1.0);
        vel_sat_count++;
    }

    if (vel_sat_count < vel_params) return true;

    // 求解速度的最小二乘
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

    solution.vx = x_hat_vel[0];
    solution.vy = x_hat_vel[1];
    solution.vz = x_hat_vel[2];
    solution.clock_drift = x_hat_vel[3];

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
    pos[0] = lat;
    pos[1] = lon;
    pos[2] = h;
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
    double lat = pos[0];
    double lon = pos[1];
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

    error.e = enu[0];
    error.n = enu[1];
    error.u = enu[2];
    return error;
}