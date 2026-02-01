#pragma once
#ifndef RTK_H
#define RTK_H

#include "gnss_type.h"
#include <vector>
#include <map>
#include <string>

/**
 * @brief RTK解算状态
 */
enum class RTKStatus {
    NONE,   // 无解
    FLOAT,  // 浮点解
    FIX     // 固定解
};

/**
 * @brief RTK处理选项
 */
struct ProcessOptions {
    double elevation_mask_deg = 15.0;      // 高度角掩膜 (deg)
    double pseudorange_std_dev = 1;      // 伪距标准差 (m)
    double carrier_phase_std_dev = 0.003;  // 载波相位标准差 (m)
    double ratio_threshold = 2.0;          // 模糊度固定Ratio检验阈值
};

/**
 * @brief 卫星状态（周跳检测）
 */
struct SatStatus {
    double az = 0.0, el = 0.0;          // 方位角、高度角
    bool has_slip_L1 = false;           // L1周跳标志
    bool has_slip_L2 = false;           // L2周跳标志
    double gf_combo_prev = 0.0;         // 上历元GF组合
    bool gf_valid = false;              // GF组合有效性
};

/**
 * @brief RTK解算器类
 *
 * 功能：
 * - 共视卫星选择
 * - 周跳检测（GF组合）
 * - 双差观测方程构建
 * - 最小二乘估计
 * - LAMBDA模糊度固定
 */
class RtkSolver {

public:
    double getLastRatio() const { return last_ratio_; }

    RtkSolver(const ProcessOptions& options = ProcessOptions());

    /**
     * @brief 处理单历元数据
     * @param rover_obs 流动站观测
     * @param base_obs 基准站观测
     * @param gps_eph GPS星历
     * @param bds_eph BDS星历
     * @param base_xyz 基准站坐标
     * @param solution 输出解
     * @return RTKStatus 解算状态
     */
    RTKStatus processEpoch(const EpochObservation& rover_obs,
        const EpochObservation& base_obs,
        const std::map<int, Ephemeris>& gps_eph,
        const std::map<int, Ephemeris>& bds_eph,
        const double* base_xyz,
        PositionSolution& solution);

private:
    double last_ratio_ = 0.0;  // 存储最后一个ratio值
    /**
     * @brief 共视卫星数据
     */
    struct CommonSatData {
        int prn;
        std::string system;
        SatPosition sat_pos;
        const SatelliteObservation* rover_obs;  // 流动站观测
        const SatelliteObservation* base_obs;   // 基准站观测
        double az = 0.0, el = 0.0;              // 方位角、高度角
    };

    /**
     * @brief 选择共视卫星
     * @return std::vector<CommonSatData> 共视卫星列表
     */
    std::vector<CommonSatData> selectCommonSatellites(const EpochObservation& rover_obs,
        const EpochObservation& base_obs,
        const std::map<int, Ephemeris>& gps_eph,
        const std::map<int, Ephemeris>& bds_eph,
        const double* rover_approx_xyz);

    /**
     * @brief 周跳检测（几何无关组合GF）
     */
    void detectCycleSlips(std::vector<CommonSatData>& common_sats);

    /**
     * @brief 构建双差观测方程
     */
    bool buildDoubleDifferenceEquations(const std::vector<CommonSatData>& common_sats,
        const double* rover_approx_xyz,
        const double* base_xyz,
        std::vector<double>& L,      // 观测向量
        std::vector<double>& H,      // 设计矩阵
        std::vector<double>& R);     // 权矩阵

    /**
     * @brief 最小二乘参数估计
     */
    bool estimateParametersLSQ(const std::vector<double>& L,
        const std::vector<double>& H,
        const std::vector<double>& R,
        std::vector<double>& x_hat,
        std::vector<double>& P);

    /**
     * @brief 模糊度固定（LAMBDA算法）
     */
    bool resolveAmbiguities(const std::vector<double>& float_amb,
        const std::vector<double>& P_amb,
        std::vector<double>& fixed_amb);

    /**
     * @brief 应用固定解对坐标进行最终修正
     */
    bool applyFixedSolution(const std::vector<double>& N_inv,
        const std::vector<double>& float_amb,
        const std::vector<double>& fixed_amb,
        PositionSolution& solution);

    /**
     * @brief 计算方位角和高度角
     */
    void calculateAzEl(const double* sat_pos_xyz, const double* sta_pos_xyz, double& az, double& el);

    ProcessOptions options_;  // 处理选项
    std::map<std::pair<std::string, int>, SatStatus> sat_statuses_;  // 卫星状态

    // 恢复成员变量用于存储 LSQ 结果
    std::vector<double> float_states_;        // 浮点解状态向量 (用于 applyFixedSolution)
    std::vector<double> state_covariance_;    // 状态协方差 P = N_inv (用于 applyFixedSolution)
};

/**
 * @brief RTK处理函数（全局接口）
 */
RTKStatus perform_rtk(const EpochObservation& rover_obs,
    const EpochObservation& base_obs,
    const std::map<int, Ephemeris>& gps_eph,
    const std::map<int, Ephemeris>& bds_eph,
    const double* base_xyz,
    PositionSolution& solution);

#endif