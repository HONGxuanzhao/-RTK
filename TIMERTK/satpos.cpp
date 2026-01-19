#include "satpos.h"
#include <cmath>
#include <string>
#include <sstream>
#include <iomanip>
#include <ctime>
#include <vector>
#include <algorithm>
#pragma warning(disable: 4996)
// 矩阵求逆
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
            double sum = 0.0;
            for (int k = 0; k < n; k++) {
                sum += a[i * n + k] * b[k * p + j];
            }
            c[i * p + j] = sum;
        }
    }
}

// 计算 GPS 卫星位置
SatPosition calculate_gps_position(const Ephemeris& eph, double reception_sow, double pseudo_range) {
    SatPosition result = { 0, 0, 0, 0, 0, 0, 0, 0, false };
    // 1. 计算信号发射时刻 (Transmission Time)
    // t_trans = t_recv - P/c
    double travel_time = pseudo_range / C_LIGHT;
    double transmission_sow = reception_sow - travel_time;
    result.transmission_sow = transmission_sow;
    double sqrtA = std::sqrt(eph.sqrtA);

    // 2. 计算归化时间 tk
    // tk = t - toe (Time of Ephemeris)
    // 需要处理周交叉 (Week Crossover)
    double tk = transmission_sow - eph.toe;
    if (tk > 302400.0) tk -= SECPERWEEK;
    if (tk < -302400.0) tk += SECPERWEEK;

    // 3. 计算平均运动角速度 n
    // n = sqrt(GM / A^3) + delta_n
    double n0 = std::sqrt(GM_GPS) / std::pow(sqrtA, 3.0);
    double n = n0 + eph.delta_n;

    // 4. 计算平近点角 Mk (Mean Anomaly)
    double Mk = eph.M0 + n * tk;

    // 5. 迭代解开普勒方程 (Kepler's Equation) 求解偏近点角 Ek (Eccentric Anomaly)
    // Mk = Ek - e * sin(Ek)
    double Ek = Mk;
    double Ek_prev;
    for (int i = 0; i < 10; ++i) {
        Ek_prev = Ek;
        Ek = Mk + eph.e * std::sin(Ek_prev);
        if (std::abs(Ek - Ek_prev) < 1e-12) break;
    }

    // 6. 计算卫星钟差 (Clock Bias)
    // dt = af0 + af1(t - toc) + af2(t - toc)^2 + Relativity
    double dtc = transmission_sow - eph.toc;
    if (dtc > 302400.0) dtc -= SECPERWEEK;
    if (dtc < -302400.0) dtc += SECPERWEEK;
    result.clock_bias = eph.af0 + eph.af1 * dtc + eph.af2 * dtc * dtc;
    // 相对论效应改正
    result.clock_bias += F_RELATIVITY * eph.e * sqrtA * std::sin(Ek);
    result.clock_bias -= eph.tgd; // 群延迟差
    result.clock_drift = eph.af1 + 2.0 * eph.af2 * dtc; // 钟漂

    // 7. 计算真近点角 vk (True Anomaly)
    double vk = std::atan2(std::sqrt(1.0 - eph.e * eph.e) * std::sin(Ek), std::cos(Ek) - eph.e);

    // 8. 计算升交距角 Phik (Argument of Latitude)
    double Phik = vk + eph.omega;

    // 9. 计算二阶谐波摄动改正项 (Second Harmonic Perturbations)
    double sin2Phik = std::sin(2.0 * Phik);
    double cos2Phik = std::cos(2.0 * Phik);
    double du = eph.cus * sin2Phik + eph.cuc * cos2Phik; // 纬度幅角改正
    double dr = eph.crs * sin2Phik + eph.crc * cos2Phik; // 轨道半径改正
    double di = eph.cis * sin2Phik + eph.cic * cos2Phik; // 轨道倾角改正

    // 10. 计算改正后的参数
    double uk = Phik + du;
    double rk = sqrtA * sqrtA * (1.0 - eph.e * std::cos(Ek)) + dr;
    double ik = eph.i0 + di + eph.iDot * tk;

    // 11. 计算轨道平面坐标 (Orbital Plane Coordinates)
    double x_k = rk * std::cos(uk);
    double y_k = rk * std::sin(uk);

    // 12. 计算升交点赤经 Omega_k (Corrected Longitude of Ascending Node)
    // 考虑地球自转的影响: Omega_dot * tk - Omega_e * toe
    double Omegak = eph.OMEGA0 + (eph.OMEGADot - OMEGA_GPS) * tk - OMEGA_GPS * eph.toe;

    // 13. 坐标旋转: 轨道平面 -> ECEF
    double cosOmegak = std::cos(Omegak);
    double sinOmegak = std::sin(Omegak);
    double cosik = std::cos(ik);
    double sinik = std::sin(ik);

    result.x = x_k * cosOmegak - y_k * cosik * sinOmegak;
    result.y = x_k * sinOmegak + y_k * cosik * cosOmegak;
    result.z = y_k * sinik;

    // 14. 卫星速度计算 (Velocity)
    // 需对位置公式求导: d/dt
    double Ek_dot = n / (1.0 - eph.e * std::cos(Ek));
    double vk_dot = Ek_dot * std::sqrt(1.0 - eph.e * eph.e) / (1.0 - eph.e * std::cos(Ek));
    double Phik_dot = vk_dot;

    double du_dot = 2.0 * Phik_dot * (eph.cus * cos2Phik - eph.cuc * sin2Phik);
    double dr_dot = 2.0 * Phik_dot * (eph.crs * cos2Phik - eph.crc * sin2Phik);
    double di_dot = 2.0 * Phik_dot * (eph.cis * cos2Phik - eph.cic * sin2Phik);

    double uk_dot = Phik_dot + du_dot;
    double rk_dot = sqrtA * sqrtA * eph.e * std::sin(Ek) * Ek_dot + dr_dot;
    double ik_dot = eph.iDot + di_dot;
    double Omegak_dot = eph.OMEGADot - OMEGA_GPS;

    double xk_dot = rk_dot * std::cos(uk) - rk * uk_dot * std::sin(uk);
    double yk_dot = rk_dot * std::sin(uk) + rk * uk_dot * std::cos(uk);

    // 速度转换到 ECEF
    result.vx = (xk_dot * cosOmegak - x_k * Omegak_dot * sinOmegak) -
        (yk_dot * cosik * sinOmegak + y_k * (-sinik * ik_dot) * sinOmegak + y_k * cosik * cosOmegak * Omegak_dot);
    result.vy = (xk_dot * sinOmegak + x_k * Omegak_dot * cosOmegak) +
        (yk_dot * cosik * cosOmegak + y_k * (-sinik * ik_dot) * cosOmegak - y_k * cosik * sinOmegak * Omegak_dot);
    result.vz = yk_dot * sinik + y_k * cosik * ik_dot;

    result.is_valid = true;
    return result;
}

// 计算北斗 (BDS) 卫星位置
SatPosition calculate_bds_position(const Ephemeris& eph, double reception_sow, double pseudo_range) {
    SatPosition result = { 0, 0, 0, 0, 0, 0, 0, 0, false };

    double travel_time = pseudo_range / C_LIGHT;
    double transmission_sow_gps = reception_sow - travel_time;
    result.transmission_sow = transmission_sow_gps;

    // BDS 时间需处理 14 秒的闰秒差异
    double transmission_sow_bds = transmission_sow_gps - GPST_BDT_LEAP;

    double tk = transmission_sow_bds - eph.toe;
    if (tk > 302400.0) tk -= SECPERWEEK;
    if (tk < -302400.0) tk += SECPERWEEK;

    double n0 = std::sqrt(GM_BDS) / std::pow(eph.sqrtA, 3.0);
    double n = n0 + eph.delta_n;
    double Mk = eph.M0 + n * tk;

    double Ek = Mk;
    double Ek_prev;
    for (int i = 0; i < 10; ++i) {
        Ek_prev = Ek;
        Ek = Mk + eph.e * std::sin(Ek_prev);
        if (std::abs(Ek - Ek_prev) < 1e-12) break;
    }

    double dtc = transmission_sow_bds - eph.toc;
    if (dtc > 302400.0) dtc -= SECPERWEEK;
    if (dtc < -302400.0) dtc += SECPERWEEK;
    result.clock_bias = eph.af0 + eph.af1 * dtc + eph.af2 * dtc * dtc;
    result.clock_bias += F_RELATIVITY * eph.e * eph.sqrtA * std::sin(Ek);
    result.clock_bias -= eph.tgd1; // BDS TGD1
    result.clock_drift = eph.af1 + 2.0 * eph.af2 * dtc;

    double vk = std::atan2(std::sqrt(1.0 - eph.e * eph.e) * std::sin(Ek), std::cos(Ek) - eph.e);
    double Phik = vk + eph.omega;

    double sin2Phik = std::sin(2.0 * Phik);
    double cos2Phik = std::cos(2.0 * Phik);
    double du = eph.cus * sin2Phik + eph.cuc * cos2Phik;
    double dr = eph.crs * sin2Phik + eph.crc * cos2Phik;
    double di = eph.cis * sin2Phik + eph.cic * cos2Phik;

    double uk = Phik + du;
    double rk = eph.sqrtA * eph.sqrtA * (1.0 - eph.e * std::cos(Ek)) + dr;
    double ik = eph.i0 + di + eph.iDot * tk;

    // BDS 特殊处理: GEO 卫星 (PRN 1-5, 59-63) 的 Omega_k 计算不同
    double Omegak;
    if ((eph.prn >= 1 && eph.prn <= 5) || (eph.prn >= 59 && eph.prn <= 63)) {
        // GEO: Omega_dot 仅包含摄动，不包含地球自转
        Omegak = eph.OMEGA0 + eph.OMEGADot * tk - OMEGA_BDS * eph.toe;
    }
    else {
        // MEO/IGSO: 与 GPS 类似
        Omegak = eph.OMEGA0 + (eph.OMEGADot - OMEGA_BDS) * tk - OMEGA_BDS * eph.toe;
    }

    double x_k = rk * std::cos(uk);
    double y_k = rk * std::sin(uk);

    double cosOmegak = std::cos(Omegak);
    double sinOmegak = std::sin(Omegak);
    double cosik = std::cos(ik);
    double sinik = std::sin(ik);

    // 初始坐标 (惯性系 -> 地固系转换前的中间状态)
    result.x = x_k * cosOmegak - y_k * cosik * sinOmegak;
    result.y = x_k * sinOmegak + y_k * cosik * cosOmegak;
    result.z = y_k * sinik;

    // 速度计算
    double Ek_dot = n / (1.0 - eph.e * std::cos(Ek));
    double vk_dot = Ek_dot * std::sqrt(1.0 - eph.e * eph.e) / (1.0 - eph.e * std::cos(Ek));
    double Phik_dot = vk_dot;
    double Omegak_dot;
    if ((eph.prn >= 1 && eph.prn <= 5) || (eph.prn >= 59 && eph.prn <= 63)) {
        Omegak_dot = eph.OMEGADot;
    }
    else {
        Omegak_dot = eph.OMEGADot - OMEGA_BDS;
    }
    double du_dot = 2.0 * Phik_dot * (eph.cus * cos2Phik - eph.cuc * sin2Phik);
    double dr_dot = 2.0 * Phik_dot * (eph.crs * cos2Phik - eph.crc * sin2Phik);
    double di_dot = 2.0 * Phik_dot * (eph.cis * cos2Phik - eph.cic * sin2Phik);
    double uk_dot = Phik_dot + du_dot;
    double rk_dot = eph.sqrtA * eph.sqrtA * eph.e * std::sin(Ek) * Ek_dot + dr_dot;
    double ik_dot = eph.iDot + di_dot;
    double xk_dot = rk_dot * std::cos(uk) - rk * uk_dot * std::sin(uk);
    double yk_dot = rk_dot * std::sin(uk) + rk * uk_dot * std::cos(uk);
    result.vx = (xk_dot * cosOmegak - x_k * Omegak_dot * sinOmegak) - (yk_dot * cosik * sinOmegak + y_k * (-sinik * ik_dot) * sinOmegak + y_k * cosik * cosOmegak * Omegak_dot);
    result.vy = (xk_dot * sinOmegak + x_k * Omegak_dot * cosOmegak) + (yk_dot * cosik * cosOmegak + y_k * (-sinik * ik_dot) * cosOmegak - y_k * cosik * sinOmegak * Omegak_dot);
    result.vz = yk_dot * sinik + y_k * cosik * ik_dot;

    result.is_valid = true;

    // BDS GEO 卫星的最后旋转 (Rx(-5 deg) * Rz(wt))
    if ((eph.prn >= 1 && eph.prn <= 5) || (eph.prn >= 59 && eph.prn <= 63)) {
        double curr_x = result.x;
        double curr_y = result.y;
        double Rx_k = x_k * cosOmegak - y_k * cosik * sinOmegak;
        double Ry_k = x_k * sinOmegak + y_k * cosik * cosOmegak;
        // 还原到惯性系下的旋转角
        double rot_angle = OMEGA_BDS * tk;
        double icd_x = Rx_k * std::cos(rot_angle) + Ry_k * std::sin(rot_angle);
        double icd_y = -Rx_k * std::sin(rot_angle) + Ry_k * std::cos(rot_angle);
        double icd_z = result.z;
        double diff = std::sqrt(pow(curr_x - icd_x, 2) + pow(curr_y - icd_y, 2));

        std::cout << "[DEBUG GEO Check] PRN: C" << eph.prn << std::endl;
        std::cout << "  - Time tk       : " << tk << " s" << std::endl;
        std::cout << "  - Rotation Angle: " << rot_angle * 180.0 / PI << " deg" << std::endl;
        std::cout << "  - Current Pos   : " << std::fixed << std::setprecision(2)
            << curr_x << ", " << curr_y << ", " << result.z << std::endl;
        std::cout << "  - ICD Std Pos   : " << icd_x << ", " << icd_y << ", " << icd_z << std::endl;
        std::cout << "  - ERROR Diff    : " << diff / 1000.0 << " km" << std::endl;
        std::cout << "----------------------------------------------------" << std::endl;
    }
    return result;
}
// GPS 时间转 UTC
std::string gpsTimeToUTC(int week, double secondsOfWeek) {
    const long long GPS_UNIX_EPOCH_DIFF = 315964800LL;
    long long total_gps_seconds = static_cast<long long>(week) * SECPERWEEK + static_cast<long long>(secondsOfWeek);
    long long unix_seconds_gps_time = total_gps_seconds + GPS_UNIX_EPOCH_DIFF;
    const int LEAP_SECONDS = 18;
    time_t utc_seconds = unix_seconds_gps_time - LEAP_SECONDS;

    std::tm* ptm = std::gmtime(&utc_seconds);
    std::stringstream ss;
    ss << std::put_time(ptm, "%Y-%m-%d %H:%M:%S");

    double fractional_part = secondsOfWeek - static_cast<long long>(secondsOfWeek);
    int milliseconds = static_cast<int>(fractional_part * 1000);
    ss << "." << std::setfill('0') << std::setw(3) << milliseconds;

    return ss.str();
}