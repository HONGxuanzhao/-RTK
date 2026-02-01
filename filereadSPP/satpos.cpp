#include "satpos.h"
#include <cmath>
#include <string>
#include <sstream>
#include <iomanip>
#include <ctime>
#pragma warning(disable: 4996)

// --- MODIFIED ---
// 函数被扩展，现在同时计算卫星的位置和速度
SatPosition calculate_gps_position(const Ephemeris& eph, double reception_sow, double pseudo_range) {
    SatPosition result = { 0, 0, 0, 0, 0, 0, 0, 0, false };

    // 1. 估算信号发射时刻
    double travel_time = pseudo_range / C_LIGHT;
    double transmission_sow = reception_sow - travel_time;
    result.transmission_sow = transmission_sow;
    double sqrtA = sqrt(eph.sqrtA);

    // 2. 计算 tk
    double tk = transmission_sow - eph.toe;
    if (tk > 302400.0) tk -= SECPERWEEK;
    if (tk < -302400.0) tk += SECPERWEEK;

    // 3. 计算平近点角 M_k 和 n
    double n0 = std::sqrt(GM_GPS) / std::pow(sqrtA, 3.0);
    double n = n0 + eph.delta_n;
    double Mk = eph.M0 + n * tk;

    // 4. 迭代计算偏近点角 E_k
    double Ek = Mk;
    double Ek_prev;
    for (int i = 0; i < 10; ++i) {
        Ek_prev = Ek;
        Ek = Mk + eph.e * std::sin(Ek_prev);
        if (std::abs(Ek - Ek_prev) < 1e-12) break;
    }

    // 5. 计算卫星钟差和钟速
    double dtc = transmission_sow - eph.toc;
    if (dtc > 302400.0) dtc -= SECPERWEEK;
    if (dtc < -302400.0) dtc += SECPERWEEK;
    result.clock_bias = eph.af0 + eph.af1 * dtc + eph.af2 * dtc * dtc;
    result.clock_bias += F_RELATIVITY * eph.e * sqrtA * std::sin(Ek);
    result.clock_bias -= eph.tgd;
    result.clock_drift = eph.af1 + 2.0 * eph.af2 * dtc; // <-- 新增：计算钟速

    // 6. 计算真近点角 v_k 和 升交角距 Ф_k
    double vk = std::atan2(std::sqrt(1.0 - eph.e * eph.e) * std::sin(Ek), std::cos(Ek) - eph.e);
    double Phik = vk + eph.omega;

    // 7. 计算摄动改正项
    double sin2Phik = std::sin(2.0 * Phik);
    double cos2Phik = std::cos(2.0 * Phik);
    double du = eph.cus * sin2Phik + eph.cuc * cos2Phik;
    double dr = eph.crs * sin2Phik + eph.crc * cos2Phik;
    double di = eph.cis * sin2Phik + eph.cic * cos2Phik;

    // 8. 计算改正后的轨道参数
    double uk = Phik + du;
    double rk = sqrtA * sqrtA * (1.0 - eph.e * std::cos(Ek)) + dr;
    double ik = eph.i0 + di + eph.iDot * tk;

    // 9. 计算升交点经度 Ω_k
    double Omegak = eph.OMEGA0 + (eph.OMEGADot - OMEGA_GPS) * tk - OMEGA_GPS * eph.toe;

    // 10. 计算卫星在轨道平面内的坐标 (x_k, y_k)
    double x_k = rk * std::cos(uk);
    double y_k = rk * std::sin(uk);

    // 11. 计算卫星在WGS-84坐标系中的位置 (x, y, z)
    double cosOmegak = std::cos(Omegak);
    double sinOmegak = std::sin(Omegak);
    double cosik = std::cos(ik);
    double sinik = std::sin(ik);
    result.x = x_k * cosOmegak - y_k * cosik * sinOmegak;
    result.y = x_k * sinOmegak + y_k * cosik * cosOmegak;
    result.z = y_k * sinik;

    // ========= 新增：计算卫星速度 =========
    // a. 计算各项参数的变化率
    double Ek_dot = n / (1.0 - eph.e * std::cos(Ek));
    double vk_dot = Ek_dot * std::sqrt(1.0 - eph.e * eph.e) / (1.0 - eph.e * std::cos(Ek));
    double Phik_dot = vk_dot;

    // b. 摄动改正项的变化率
    double du_dot = 2.0 * Phik_dot * (eph.cus * cos2Phik - eph.cuc * sin2Phik);
    double dr_dot = 2.0 * Phik_dot * (eph.crs * cos2Phik - eph.crc * sin2Phik);
    double di_dot = 2.0 * Phik_dot * (eph.cis * cos2Phik - eph.cic * sin2Phik);

    // c. 改正后轨道参数的变化率
    double uk_dot = Phik_dot + du_dot;
    double rk_dot = sqrtA * sqrtA * eph.e * std::sin(Ek) * Ek_dot + dr_dot;
    double ik_dot = eph.iDot + di_dot;
    double Omegak_dot = eph.OMEGADot - OMEGA_GPS;

    // d. 轨道平面内坐标的变化率
    double xk_dot = rk_dot * std::cos(uk) - rk * uk_dot * std::sin(uk);
    double yk_dot = rk_dot * std::sin(uk) + rk * uk_dot * std::cos(uk);

    // e. 对位置方程求导，得到WGS-84坐标系中的速度
    result.vx = (xk_dot * cosOmegak - x_k * Omegak_dot * sinOmegak) -
        (yk_dot * cosik * sinOmegak + y_k * (-sinik * ik_dot) * sinOmegak + y_k * cosik * cosOmegak * Omegak_dot);
    result.vy = (xk_dot * sinOmegak + x_k * Omegak_dot * cosOmegak) +
        (yk_dot * cosik * cosOmegak + y_k * (-sinik * ik_dot) * cosOmegak - y_k * cosik * sinOmegak * Omegak_dot);
    result.vz = yk_dot * sinik + y_k * cosik * ik_dot;
    // =====================================

    result.is_valid = true;
    return result;
}

// --- MODIFIED ---
// 函数被扩展，现在同时计算卫星的位置和速度
SatPosition calculate_bds_position(const Ephemeris& eph, double reception_sow, double pseudo_range) {
    SatPosition result = { 0, 0, 0, 0, 0, 0, 0, 0, false };

    // 1. 估算信号发射时刻
    double travel_time = pseudo_range / C_LIGHT;
    double transmission_sow_gps = reception_sow - travel_time;
    result.transmission_sow = transmission_sow_gps;

     double transmission_sow_bds = transmission_sow_gps - GPST_BDT_LEAP;

    // 2. 计算 tk
    double tk = transmission_sow_bds - eph.toe;
    if (tk > 302400.0) tk -= SECPERWEEK;
    if (tk < -302400.0) tk += SECPERWEEK;

    // 3. 计算平近点角 M_k 和 n
    double n0 = std::sqrt(GM_BDS) / std::pow(eph.sqrtA, 3.0);
    double n = n0 + eph.delta_n;
    double Mk = eph.M0 + n * tk;

    // 4. 迭代计算偏近点角 E_k
    double Ek = Mk;
    double Ek_prev;
    for (int i = 0; i < 10; ++i) {
        Ek_prev = Ek;
        Ek = Mk + eph.e * std::sin(Ek_prev);
        if (std::abs(Ek - Ek_prev) < 1e-12) break;
    }

    // 5. 计算卫星钟差和钟速
    double dtc = transmission_sow_bds - eph.toc;
    if (dtc > 302400.0) dtc -= SECPERWEEK;
    if (dtc < -302400.0) dtc += SECPERWEEK;
    result.clock_bias = eph.af0 + eph.af1 * dtc + eph.af2 * dtc * dtc;
    result.clock_bias += F_RELATIVITY * eph.e * eph.sqrtA * std::sin(Ek);
    result.clock_bias -= eph.tgd1;
    result.clock_drift = eph.af1 + 2.0 * eph.af2 * dtc; // <-- 新增：计算钟速

    // 6. 计算真近点角 v_k 和 升交角距 Ф_k
    double vk = std::atan2(std::sqrt(1.0 - eph.e * eph.e) * std::sin(Ek), std::cos(Ek) - eph.e);
    double Phik = vk + eph.omega;

    // 7. 计算摄动改正项
    double sin2Phik = std::sin(2.0 * Phik);
    double cos2Phik = std::cos(2.0 * Phik);
    double du = eph.cus * sin2Phik + eph.cuc * cos2Phik;
    double dr = eph.crs * sin2Phik + eph.crc * cos2Phik;
    double di = eph.cis * sin2Phik + eph.cic * cos2Phik;

    // 8. 计算改正后的轨道参数
    double uk = Phik + du;
    double rk = eph.sqrtA * eph.sqrtA * (1.0 - eph.e * std::cos(Ek)) + dr;
    double ik = eph.i0 + di + eph.iDot * tk;

    // 9. 计算升交点经度 Ω_k
    double Omegak;
    if (eph.prn >= 1 && eph.prn <= 5) { // GEO
        Omegak = eph.OMEGA0 + eph.OMEGADot * tk - OMEGA_BDS * eph.toe;
    }
    else { // IGSO/MEO
        Omegak = eph.OMEGA0 + (eph.OMEGADot - OMEGA_BDS) * tk - OMEGA_BDS * eph.toe;
    }

    // 10. 计算轨道平面内坐标 (x_k, y_k)
    double x_k = rk * std::cos(uk);
    double y_k = rk * std::sin(uk);

    // 11. 计算CGCS2000坐标系中的位置 (x, y, z)
    double cosOmegak = std::cos(Omegak);
    double sinOmegak = std::sin(Omegak);
    double cosik = std::cos(ik);
    double sinik = std::sin(ik);
    result.x = x_k * cosOmegak - y_k * cosik * sinOmegak;
    result.y = x_k * sinOmegak + y_k * cosik * cosOmegak;
    result.z = y_k * sinik;

    // ========= 新增：计算卫星速度 =========
    // a. 计算各项参数的变化率
    double Ek_dot = n / (1.0 - eph.e * std::cos(Ek));
    double vk_dot = Ek_dot * std::sqrt(1.0 - eph.e * eph.e) / (1.0 - eph.e * std::cos(Ek));
    double Phik_dot = vk_dot;
    double Omegak_dot;
    if (eph.prn >= 1 && eph.prn <= 5) { // GEO
        Omegak_dot = eph.OMEGADot;
    }
    else { // IGSO/MEO
        Omegak_dot = eph.OMEGADot - OMEGA_BDS;
    }

    // b. 摄动改正项的变化率
    double du_dot = 2.0 * Phik_dot * (eph.cus * cos2Phik - eph.cuc * sin2Phik);
    double dr_dot = 2.0 * Phik_dot * (eph.crs * cos2Phik - eph.crc * sin2Phik);
    double di_dot = 2.0 * Phik_dot * (eph.cis * cos2Phik - eph.cic * sin2Phik);

    // c. 改正后轨道参数的变化率
    double uk_dot = Phik_dot + du_dot;
    double rk_dot = eph.sqrtA * eph.sqrtA * eph.e * std::sin(Ek) * Ek_dot + dr_dot;
    double ik_dot = eph.iDot + di_dot;

    // d. 轨道平面内坐标的变化率
    double xk_dot = rk_dot * std::cos(uk) - rk * uk_dot * std::sin(uk);
    double yk_dot = rk_dot * std::sin(uk) + rk * uk_dot * std::cos(uk);

    // e. 对位置方程求导，得到CGCS2000坐标系中的速度
    result.vx = (xk_dot * cosOmegak - x_k * Omegak_dot * sinOmegak) -
        (yk_dot * cosik * sinOmegak + y_k * (-sinik * ik_dot) * sinOmegak + y_k * cosik * cosOmegak * Omegak_dot);
    result.vy = (xk_dot * sinOmegak + x_k * Omegak_dot * cosOmegak) +
        (yk_dot * cosik * cosOmegak + y_k * (-sinik * ik_dot) * cosOmegak - y_k * cosik * sinOmegak * Omegak_dot);
    result.vz = yk_dot * sinik + y_k * cosik * ik_dot;
    // =====================================

    result.is_valid = true;
    return result;
}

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