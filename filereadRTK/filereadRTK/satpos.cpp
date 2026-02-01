#include "satpos.h"
#include <cmath>
#include <string>
#include <sstream>
#include <iomanip>
#include <ctime>
#pragma warning(disable: 4996)

/**
 * @brief 计算GPS卫星位置和钟差
 *
 * 算法依据：ICD-GPS-200 rev L
 *
 * 计算步骤：
 * 1. 计算信号传播时间 Δt = ρ/c
 * 2. 计算发射时刻 t_tx = t_rx - Δt
 * 3. 计算归化时间 tk = t_tx - toe
 * 4. 计算平均角速度 n = n₀ + Δn
 * 5. 计算平近点角 Mk = M₀ + n·tk
 * 6. 解开普勒方程 Ek = Mk + e·sin(Ek)（迭代）
 * 7. 计算卫星钟差 δt = a_f0 + a_f1·dt + a_f2·dt² - T_GD + Δt_rel
 * 8. 计算真近点角 v_k = atan2(√(1-e²)sinE, cosE - e)
 * 9. 计算纬度幅角 Φk = v_k + ω
 * 10. 调和校正：δu = C_us·sin2Φ + C_uc·cos2Φ
 * δr = C_rs·sin2Φ + C_rc·cos2Φ
 * δi = C_is·sin2Φ + C_ic·cos2Φ
 * 11. 计算轨道半径 r_k = a(1 - e·cosE) + δr
 * 12. 计算轨道平面坐标 (x', y')
 * 13. 计算升交点赤经 Ω_k = Ω₀ + (Ω_dot - ω_E)tk - ω_E·toe
 * 14. 转换到ECEF坐标系
 * 15. 计算卫星速度（导数）
 *
 * @param eph GPS星历
 * @param reception_sow 接收时刻（GPS周内秒）
 * @param pseudo_range 伪距（用于计算信号传播时间）
 * @return SatPosition 卫星位置、速度、钟差、钟漂
 */
SatPosition calculate_gps_position(const Ephemeris& eph, double reception_sow, double pseudo_range) {
    SatPosition result = { 0, 0, 0, 0, 0, 0, 0, 0, false };

    // 1. 信号传播时间和发射时刻
    double travel_time = pseudo_range / C_LIGHT;
    double transmission_sow = reception_sow - travel_time;
    result.transmission_sow = transmission_sow;
    double sqrtA = std::sqrt(eph.sqrtA);

    // 2. 归化时间（考虑周跳）
    double tk = transmission_sow - eph.toe;
    if (tk > 302400.0) tk -= SECPERWEEK;
    if (tk < -302400.0) tk += SECPERWEEK;

    // 3. 平均角速度
    double n0 = std::sqrt(GM_GPS) / std::pow(sqrtA, 3.0);
    double n = n0 + eph.delta_n;

    // 4. 平近点角
    double Mk = eph.M0 + n * tk;

    // 5. 解开普勒方程（迭代10次）
    double Ek = Mk;
    double Ek_prev;
    for (int i = 0; i < 10; ++i) {
        Ek_prev = Ek;
        Ek = Mk + eph.e * std::sin(Ek_prev);
        if (std::abs(Ek - Ek_prev) < 1e-12) break;
    }

    // 6. 卫星钟差计算（多项式+相对论效应+TGD）
    double dtc = transmission_sow - eph.toc;
    if (dtc > 302400.0) dtc -= SECPERWEEK;
    if (dtc < -302400.0) dtc += SECPERWEEK;
    result.clock_bias = eph.af0 + eph.af1 * dtc + eph.af2 * dtc * dtc;
    result.clock_bias += F_RELATIVITY * eph.e * sqrtA * std::sin(Ek);  // 相对论效应
    result.clock_bias -= eph.tgd;  // 群延迟校正
    result.clock_drift = eph.af1 + 2.0 * eph.af2 * dtc;

    // 7. 真近点角
    double vk = std::atan2(std::sqrt(1.0 - eph.e * eph.e) * std::sin(Ek), std::cos(Ek) - eph.e);
    double Phik = vk + eph.omega;

    // 8. 调和校正（二阶带谐项）
    double sin2Phik = std::sin(2.0 * Phik);
    double cos2Phik = std::cos(2.0 * Phik);
    double du = eph.cus * sin2Phik + eph.cuc * cos2Phik;  // 纬度幅角校正
    double dr = eph.crs * sin2Phik + eph.crc * cos2Phik;  // 轨道半径校正
    double di = eph.cis * sin2Phik + eph.cic * cos2Phik;  // 轨道倾角校正

    // 9. 校正后轨道参数
    double uk = Phik + du;
    double rk = sqrtA * sqrtA * (1.0 - eph.e * std::cos(Ek)) + dr;
    double ik = eph.i0 + di + eph.iDot * tk;

    // 10. 升交点赤经（考虑地球自转）
    double Omegak = eph.OMEGA0 + (eph.OMEGADot - OMEGA_GPS) * tk - OMEGA_GPS * eph.toe;

    // 11. 轨道平面坐标
    double x_k = rk * std::cos(uk);
    double y_k = rk * std::sin(uk);

    // 12. ECEF坐标转换
    double cosOmegak = std::cos(Omegak);
    double sinOmegak = std::sin(Omegak);
    double cosik = std::cos(ik);
    double sinik = std::sin(ik);
    result.x = x_k * cosOmegak - y_k * cosik * sinOmegak;
    result.y = x_k * sinOmegak + y_k * cosik * cosOmegak;
    result.z = y_k * sinik;

    // 13. 速度计算（导数）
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

    result.vx = (xk_dot * cosOmegak - x_k * Omegak_dot * sinOmegak) -
        (yk_dot * cosik * sinOmegak + y_k * (-sinik * ik_dot) * sinOmegak + y_k * cosik * cosOmegak * Omegak_dot);
    result.vy = (xk_dot * sinOmegak + x_k * Omegak_dot * cosOmegak) +
        (yk_dot * cosik * cosOmegak + y_k * (-sinik * ik_dot) * cosOmegak - y_k * cosik * sinOmegak * Omegak_dot);
    result.vz = yk_dot * sinik + y_k * cosik * ik_dot;

    result.is_valid = true;
    return result;
}

/**
 * @brief 计算BDS卫星位置和钟差
 *
 * 算法依据：北斗卫星导航系统ICD（3.0版）
 *
 * 与GPS的主要区别：
 * 1. 时间系统：BDT与GPST有14秒偏差
 * 2. GEO卫星的Ω_dot不计地球自转
 * 3. 使用不同的引力常数 GM_BDS
 * 4. TGD分为tgd1和tgd2
 *
 * @param eph BDS星历
 * @param reception_sow 接收时刻（GPS周内秒）
 * @param pseudo_range 伪距
 * @return SatPosition 卫星位置和钟差
 */
SatPosition calculate_bds_position(const Ephemeris& eph, double reception_sow, double pseudo_range) {
    SatPosition result = { 0, 0, 0, 0, 0, 0, 0, 0, false };

    // 1. 信号传播时间
    double travel_time = pseudo_range / C_LIGHT;
    double transmission_sow_gps = reception_sow - travel_time;
    result.transmission_sow = transmission_sow_gps;

    // 2. BDT时间 = GPS时间 - 14秒
    double transmission_sow_bds = transmission_sow_gps - GPST_BDT_LEAP;

    // 3. 归化时间
    double tk = transmission_sow_bds - eph.toe;
    if (tk > 302400.0) tk -= SECPERWEEK;
    if (tk < -302400.0) tk += SECPERWEEK;

    // 4. 平均角速度
    double n0 = std::sqrt(GM_BDS) / std::pow(eph.sqrtA, 3.0);
    double n = n0 + eph.delta_n;

    // 5. 平近点角
    double Mk = eph.M0 + n * tk;

    // 6. 解开普勒方程
    double Ek = Mk;
    double Ek_prev;
    for (int i = 0; i < 10; ++i) {
        Ek_prev = Ek;
        Ek = Mk + eph.e * std::sin(Ek_prev);
        if (std::abs(Ek - Ek_prev) < 1e-12) break;
    }

    // 7. 卫星钟差
    double dtc = transmission_sow_bds - eph.toc;
    if (dtc > 302400.0) dtc -= SECPERWEEK;
    if (dtc < -302400.0) dtc += SECPERWEEK;
    result.clock_bias = eph.af0 + eph.af1 * dtc + eph.af2 * dtc * dtc;
    result.clock_bias += F_RELATIVITY * eph.e * eph.sqrtA * std::sin(Ek);
    result.clock_bias -= eph.tgd1;
    result.clock_drift = eph.af1 + 2.0 * eph.af2 * dtc;

    // 8. 轨道参数计算
    double vk = std::atan2(std::sqrt(1.0 - eph.e * eph.e) * std::sin(Ek), std::cos(Ek) - eph.e);
    double Phik = vk + eph.omega;

    double sin2Phik = std::sin(2.0 * Phik);
    double cos2Phik = std::cos(2.0 * Phik);

    double uk = Phik + eph.cus * sin2Phik + eph.cuc * cos2Phik;
    double rk = eph.sqrtA * eph.sqrtA * (1.0 - eph.e * std::cos(Ek)) + eph.crs * sin2Phik + eph.crc * cos2Phik;
    double ik = eph.i0 + eph.cis * sin2Phik + eph.cic * cos2Phik + eph.iDot * tk;

    // 9. 区分 GEO 和 Non-GEO 的升交点赤经计算
    bool is_geo = (eph.prn >= 1 && eph.prn <= 5) || (eph.prn >= 59 && eph.prn <= 63);
    double Omegak, Omegak_dot;

    if (is_geo) {
        // GEO: 计算惯性系下的升交点赤经 (不减去 OMEGA_BDS * tk)
        Omegak = eph.OMEGA0 + eph.OMEGADot * tk - OMEGA_BDS * eph.toe;
        Omegak_dot = eph.OMEGADot;
    }
    else {
        // MEO/IGSO: 直接计算 ECEF 下的升交点赤经
        Omegak = eph.OMEGA0 + (eph.OMEGADot - OMEGA_BDS) * tk - OMEGA_BDS * eph.toe;
        Omegak_dot = eph.OMEGADot - OMEGA_BDS;
    }

    // 10. 计算轨道平面坐标
    double x_k = rk * std::cos(uk);
    double y_k = rk * std::sin(uk);

    // 11. 旋转至中间坐标系 (MEO/IGSO为最终ECEF，GEO为惯性系)
    double cosOmegak = std::cos(Omegak);
    double sinOmegak = std::sin(Omegak);
    double cosik = std::cos(ik);
    double sinik = std::sin(ik);

    double x_tmp = x_k * cosOmegak - y_k * cosik * sinOmegak;
    double y_tmp = x_k * sinOmegak + y_k * cosik * cosOmegak;
    double z_tmp = y_k * sinik;

    // 速度计算辅助变量
    double Ek_dot = n / (1.0 - eph.e * std::cos(Ek));
    double vk_dot = Ek_dot * std::sqrt(1.0 - eph.e * eph.e) / (1.0 - eph.e * std::cos(Ek));
    double uk_dot = vk_dot + 2.0 * vk_dot * (eph.cus * cos2Phik - eph.cuc * sin2Phik);
    double rk_dot = eph.sqrtA * eph.sqrtA * eph.e * std::sin(Ek) * Ek_dot + 2.0 * vk_dot * (eph.crs * cos2Phik - eph.crc * sin2Phik);
    double ik_dot = eph.iDot + 2.0 * vk_dot * (eph.cis * cos2Phik - eph.cic * sin2Phik);

    double xk_dot = rk_dot * std::cos(uk) - rk * uk_dot * std::sin(uk);
    double yk_dot = rk_dot * std::sin(uk) + rk * uk_dot * std::cos(uk);

    double vx_tmp = (xk_dot * cosOmegak - x_k * Omegak_dot * sinOmegak) -
        (yk_dot * cosik * sinOmegak + y_k * (-sinik * ik_dot) * sinOmegak + y_k * cosik * cosOmegak * Omegak_dot);
    double vy_tmp = (xk_dot * sinOmegak + x_k * Omegak_dot * cosOmegak) +
        (yk_dot * cosik * cosOmegak + y_k * (-sinik * ik_dot) * cosOmegak - y_k * cosik * sinOmegak * Omegak_dot);
    double vz_tmp = yk_dot * sinik + y_k * cosik * ik_dot;

    // 12. 最终坐标转换
    if (is_geo) {
        // GEO: 增加显式的地球自转修正 (Inertial -> ECEF)
        double alpha = OMEGA_BDS * tk;
        double cos_a = std::cos(alpha);
        double sin_a = std::sin(alpha);

        result.x = x_tmp * cos_a + y_tmp * sin_a;
        result.y = -x_tmp * sin_a + y_tmp * cos_a;
        result.z = z_tmp;

        result.vx = (vx_tmp * cos_a + vy_tmp * sin_a) + OMEGA_BDS * result.y;
        result.vy = (-vx_tmp * sin_a + vy_tmp * cos_a) - OMEGA_BDS * result.x;
        result.vz = vz_tmp;
    }
    else {
        // MEO/IGSO: 已经是 ECEF
        result.x = x_tmp;
        result.y = y_tmp;
        result.z = z_tmp;
        result.vx = vx_tmp;
        result.vy = vy_tmp;
        result.vz = vz_tmp;
    }

    result.is_valid = true;
    return result;
}

/**
 * @brief GPS时间转换为UTC时间字符串
 *
 * 转换步骤：
 * 1. GPS秒 = week × 604800 + sow
 * 2. UNIX时间 = GPS秒 + 315964800 (GPS-UNIX epoch差)
 * 3. UTC时间 = UNIX时间 - leap_seconds
 * 4. 格式化为字符串
 *
 * @param week GPS周
 * @param secondsOfWeek 周内秒
 * @return std::string UTC时间字符串 (YYYY-MM-DD HH:MM:SS.sss)
 */
std::string gpsTimeToUTC(int week, double secondsOfWeek) {
    // GPS epoch: 1980-01-06
    // UNIX epoch: 1970-01-01
    // 差值: 315964800秒 + leap_seconds
    const long long GPS_UNIX_EPOCH_DIFF = 315964800LL;
    long long total_gps_seconds = static_cast<long long>(week) * SECPERWEEK + static_cast<long long>(secondsOfWeek);
    long long unix_seconds_gps_time = total_gps_seconds + GPS_UNIX_EPOCH_DIFF;
    const int LEAP_SECONDS = 18;  // 当前 leap seconds（需定期更新）
    time_t utc_seconds = unix_seconds_gps_time - LEAP_SECONDS;

    std::tm* ptm = std::gmtime(&utc_seconds);
    std::stringstream ss;
    ss << std::put_time(ptm, "%Y-%m-%d %H:%M:%S");

    // 添加毫秒部分
    double fractional_part = secondsOfWeek - static_cast<long long>(secondsOfWeek);
    int milliseconds = static_cast<int>(fractional_part * 1000);
    ss << "." << std::setfill('0') << std::setw(3) << milliseconds;

    return ss.str();
}