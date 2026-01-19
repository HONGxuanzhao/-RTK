#pragma once
#ifndef RTK_H
#define RTK_H

#include "gnss_type.h"
#include <vector>
#include <map>
#include <string>

enum class RTKStatus {
    NONE,
    FLOAT,
    FIX
};

struct ProcessOptions {
    double elevation_mask_deg = 15.0;
    double pseudorange_std_dev = 1;
    double carrier_phase_std_dev = 0.003;
    double ratio_threshold = 2.0;
};

struct SatStatus {
    double az = 0.0, el = 0.0;
    bool has_slip_L1 = false;
    bool has_slip_L2 = false;
    double gf_combo_prev = 0.0;
    bool gf_valid = false;
};

class RtkSolver {

public:
    double getLastRatio() const { return last_ratio_; }

    RtkSolver(const ProcessOptions& options = ProcessOptions());

    RTKStatus processEpoch(const EpochObservation& rover_obs,
        const EpochObservation& base_obs,
        const std::map<int, Ephemeris>& gps_eph,
        const std::map<int, Ephemeris>& bds_eph,
        const double* base_xyz,
        PositionSolution& solution);

private:
    double last_ratio_ = 0.0;

    struct CommonSatData {
        int prn;
        std::string system;
        SatPosition sat_pos;
        const SatelliteObservation* rover_obs;
        const SatelliteObservation* base_obs;
        double az = 0.0, el = 0.0;
    };

    std::vector<CommonSatData> selectCommonSatellites(const EpochObservation& rover_obs,
        const EpochObservation& base_obs,
        const std::map<int, Ephemeris>& gps_eph,
        const std::map<int, Ephemeris>& bds_eph,
        const double* rover_approx_xyz);

    void detectCycleSlips(std::vector<CommonSatData>& common_sats);

    bool buildDoubleDifferenceEquations(const std::vector<CommonSatData>& common_sats,
        const double* rover_approx_xyz,
        const double* base_xyz,
        std::vector<double>& L,
        std::vector<double>& H,
        std::vector<double>& R);

    bool estimateParametersLSQ(const std::vector<double>& L,
        const std::vector<double>& H,
        const std::vector<double>& R,
        std::vector<double>& x_hat,
        std::vector<double>& P);

    bool resolveAmbiguities(const std::vector<double>& float_amb,
        const std::vector<double>& P_amb,
        std::vector<double>& fixed_amb);

    bool applyFixedSolution(const std::vector<double>& N_inv,
        const std::vector<double>& float_amb,
        const std::vector<double>& fixed_amb,
        PositionSolution& solution);

    void calculateAzEl(const double* sat_pos_xyz, const double* sta_pos_xyz, double& az, double& el);

    ProcessOptions options_;
    std::map<std::pair<std::string, int>, SatStatus> sat_statuses_;

    std::vector<double> float_states_;
    std::vector<double> state_covariance_;
};

RTKStatus perform_rtk(const EpochObservation& rover_obs,
    const EpochObservation& base_obs,
    const std::map<int, Ephemeris>& gps_eph,
    const std::map<int, Ephemeris>& bds_eph,
    const double* base_xyz,
    PositionSolution& solution);

#endif