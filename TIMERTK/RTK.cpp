#include "RTK.h"
#include "satpos.h"
#include <iostream>
#include <algorithm>
#include <cmath>
#include <vector>
#include <limits>
#include <iomanip>
#include <cstring>
#include <cstdlib> 
#include <cstdio>

extern void ecef2pos(const double* r, double* pos);
#define LOOPMAX     500000
#define SGN(x)      ((x)<=0.0?-1.0:1.0)
#define ROUND(x)    (floor((x)+0.5))
#define SWAP(x,y)   do {double tmp_; tmp_=x; x=y; y=tmp_;} while (0)
static double* mat_new(int n, int m) {
    double* p;
    if (n <= 0 || m <= 0) return NULL;
    if (!(p = (double*)std::malloc(sizeof(double) * n * m))) {
        return NULL;
    }
    return p;
}

static double* zeros(int n, int m) {
    double* p;
    if (n <= 0 || m <= 0) return NULL;
    if (!(p = (double*)std::calloc(n * m, sizeof(double)))) {
        return NULL;
    }
    return p;
}

static double* eye(int n) {
    double* p;
    int i;
    if ((p = zeros(n, n))) for (i = 0; i < n; i++) p[i + i * n] = 1.0;
    return p;
}

static void matcpy(double* A, const double* B, int n, int m) {
    memcpy(A, B, sizeof(double) * n * m);
}

static void matmul_local(const char* tr, int n, int k, int m, double alpha, const double* A, const double* B, double beta, double* C) {
    double d;
    int i, j, x, f = tr[0] == 'N' ? (tr[1] == 'N' ? 1 : 2) : (tr[1] == 'N' ? 3 : 4);
    for (i = 0; i < n; i++) for (j = 0; j < k; j++) {
        d = 0.0;
        switch (f) {
        case 1: for (x = 0; x < m; x++) d += A[i + x * n] * B[x + j * m]; break;
        case 2: for (x = 0; x < m; x++) d += A[i + x * n] * B[j + x * k]; break;
        case 3: for (x = 0; x < m; x++) d += A[x + i * m] * B[x + j * m]; break;
        case 4: for (x = 0; x < m; x++) d += A[x + i * m] * B[j + x * k]; break;
        }
        if (beta == 0.0) C[i + j * n] = alpha * d; else C[i + j * n] = alpha * d + beta * C[i + j * n];
    }
}

static int matinv_local(double* A, int n) {
    double* invA = mat_new(n, n);
    if (!invA) return -1;
    int info = matrix_inv(n, A, invA);
    if (info == 0) {
        matcpy(A, invA, n, n);
    }
    std::free(invA);
    return info;
}

static int solve(const char* tr, const double* A, const double* Y, int n, int m, double* X) {
    double* B = mat_new(n, n);
    int info;
    if (!B) return -1;

    matcpy(B, A, n, n);
    if (!(info = matinv_local(B, n))) {
        matmul_local(tr[0] == 'N' ? "NN" : "TN", n, m, n, 1.0, B, Y, 0.0, X);
    }
    std::free(B);
    return info;
}
// LAMBDA (Least-squares Ambiguity Decorrelation Adjustment) 算法核心部分
// 数学原理：
// 整数模糊度估计问题可以描述为求解整数向量 z，使得 (z - a_hat)^T Q^{-1} (z - a_hat) 最小。
// 1. LDL^T 分解: 将协方差矩阵 Q 分解为 Q = L * D * L^T
// L 是下三角矩阵 (对角线为1)，D 是对角矩阵
static int LD(int n, const double* Q, double* L, double* D) {
    int i, j, k, info = 0;
    double a, * A = mat_new(n, n);
    if (!A) return -1;

    matcpy(A, Q, n, n);
    for (i = n - 1; i >= 0; i--) {
        // D[i] 必须大于 0，否则矩阵不是正定的
        if ((D[i] = A[i + i * n]) <= 0.0) {
            std::cout << "[LAMBDA DEBUG] LD Factorization Failed at index " << i
                << ". D[i] = " << std::scientific << std::setprecision(10) << D[i]
                << " (Should be > 0)" << std::endl;
            info = -1;
            break;
        }
        a = sqrt(D[i]);
        for (j = 0; j <= i; j++) L[i + j * n] = A[i + j * n] / a;
        for (j = 0; j <= i - 1; j++) for (k = 0; k <= j; k++) A[j + k * n] -= L[i + k * n] * L[i + j * n];
        for (j = 0; j <= i; j++) L[i + j * n] /= L[i + i * n];
    }
    std::free(A);
    return info;
}
// 2. 整数高斯变换 (Gauss Transformation): 用于去相关
static void gauss(int n, double* L, double* Z, int i, int j) {
    int k, mu;
    // 取整操作，确保变换后的 Z 矩阵仍为整数矩阵
    if ((mu = (int)ROUND(L[i + j * n])) != 0) {
        for (k = i; k < n; k++) L[k + n * j] -= (double)mu * L[k + i * n];
        for (k = 0; k < n; k++) Z[k + n * j] -= (double)mu * Z[k + i * n];
    }
}
// 3. 排列变换 (Permutation): 调整模糊度顺序以优化搜索
static void perm(int n, double* L, double* D, int j, double del, double* Z) {
    int k;
    double eta, lam, a0, a1;

    eta = D[j] / del;
    lam = D[j + 1] * L[j + 1 + j * n] / del;
    D[j] = eta * D[j + 1]; D[j + 1] = del;
    for (k = 0; k <= j - 1; k++) {
        a0 = L[j + k * n]; a1 = L[j + 1 + k * n];
        L[j + k * n] = -L[j + 1 + j * n] * a0 + a1;
        L[j + 1 + k * n] = eta * a0 + lam * a1;
    }
    L[j + 1 + j * n] = lam;
    for (k = j + 2; k < n; k++) SWAP(L[k + j * n], L[k + (j + 1) * n]);
    for (k = 0; k < n; k++) SWAP(Z[k + j * n], Z[k + (j + 1) * n]);
}
// 4. 降维过程 (Reduction): 结合 Gauss 变换和 Permutation，使 Q 矩阵去相关
static void reduction(int n, double* L, double* D, double* Z) {
    int i, j, k;
    double del;
    j = n - 2; k = n - 2;
    while (j >= 0) {
        if (j <= k) for (i = j + 1; i < n; i++) gauss(n, L, Z, i, j);
        del = D[j] + L[j + 1 + j * n] * L[j + 1 + j * n] * D[j + 1];
        if (del + 1E-6 < D[j + 1]) { // 检查是否需要交换
            perm(n, L, D, j, del, Z);
            k = j; j = n - 2;
        }
        else j--;
    }
}
// 5. 搜索过程 (Search): 在去相关后的空间中进行离散搜索
// 这是一个深度优先搜索，寻找满足椭球约束的整数候选解
static int search(int n, int m, const double* L, const double* D,
    const double* zs, double* zn, double* s) {
    int i, j, k, c, nn = 0, imax = 0;
    double newdist, maxdist = 1E99, y;

    double* S = (double*)std::calloc(n * n, sizeof(double));
    double* dist = (double*)std::malloc(n * sizeof(double));
    double* zb = (double*)std::malloc(n * sizeof(double));
    double* z = (double*)std::malloc(n * sizeof(double));
    double* step = (double*)std::malloc(n * sizeof(double));

    if (!S || !dist || !zb || !z || !step) {
        std::free(S); std::free(dist); std::free(zb); std::free(z); std::free(step);
        return -1;
    }
    k = n - 1; dist[k] = 0.0;
    zb[k] = zs[k];
    z[k] = ROUND(zb[k]); y = zb[k] - z[k]; step[k] = SGN(y);

    for (c = 0; c < LOOPMAX; c++) {
        // 计算当前层级的累积距离增量: dist = dist_prev + (y^2)/D
        newdist = dist[k] + y * y / D[k];
        if (newdist < maxdist) {
            if (k != 0) { // 继续向下层搜索
                dist[--k] = newdist;
                for (i = 0; i <= k; i++)
                    S[k + i * n] = S[k + 1 + i * n] + (z[k + 1] - zb[k + 1]) * L[k + 1 + i * n];
                zb[k] = zs[k] + S[k + k * n];
                z[k] = ROUND(zb[k]); y = zb[k] - z[k]; step[k] = SGN(y);
            }
            else { // 找到一个完整的候选整数向量
                if (nn < m) { // 候选池未满
                    if (nn == 0 || newdist > s[imax]) imax = nn;
                    for (i = 0; i < n; i++) zn[i + nn * n] = z[i];
                    s[nn++] = newdist;
                }
                else { // 候选池已满，替换距离最大的那个
                    if (newdist < s[imax]) {
                        for (i = 0; i < n; i++) zn[i + imax * n] = z[i];
                        s[imax] = newdist;
                        for (i = imax = 0; i < m; i++) if (s[imax] < s[i]) imax = i;
                    }
                    maxdist = s[imax]; // 更新搜索半径
                }
                z[0] += step[0]; y = zb[0] - z[0]; step[0] = -step[0] - SGN(step[0]);
            }
        }
        else { // 当前路径超出搜索半径，回退
            if (k == n - 1) break;
            else {
                k++;
                z[k] += step[k]; y = zb[k] - z[k]; step[k] = -step[k] - SGN(step[k]);
            }
        }
    }
    // 对结果按距离排序
    for (i = 0; i < m - 1; i++) {
        for (j = i + 1; j < m; j++) {
            if (s[i] < s[j]) continue;
            SWAP(s[i], s[j]);
            for (k = 0; k < n; k++) SWAP(zn[k + i * n], zn[k + j * n]);
        }
    }

    std::free(S); std::free(dist); std::free(zb); std::free(z); std::free(step);

    if (c >= LOOPMAX) {
        std::cerr << "[LAMBDA Error] Search Loop Count Exceeded!" << std::endl;
        return -1;
    }
    return 0;
}
// LAMBDA 总入口
static int lambda_search(int n, int m, const double* a, const double* Q, double* F, double* s) {
    int info;
    double* L, * D, * Z, * z, * E;

    if (n <= 0 || m <= 0) return -1;

    L = zeros(n, n); D = mat_new(n, 1); Z = eye(n); z = mat_new(n, 1); E = mat_new(n, m);

    if (!L || !D || !Z || !z || !E) {
        std::free(L); std::free(D); std::free(Z); std::free(z); std::free(E);
        return -1;
    }

    // 1. LD 分解
    if (!(info = LD(n, Q, L, D))) {
        // 2. 去相关 (Reduction)
        reduction(n, L, D, Z);
        // 变换浮点模糊度: z = Z^T * a
        matmul_local("TN", n, 1, n, 1.0, Z, a, 0.0, z);

        // 3. 搜索整数模糊度
        if (!(info = search(n, m, L, D, z, E, s))) {
            // 4. 逆变换回原空间: F = Z^{-T} * E (由于 Z 是幺模矩阵，Z^{-T} 就是直接解线性方程)
            info = solve("T", Z, E, n, m, F);
        }
    }
    else {
        std::cerr << "[LAMBDA Error] LD Factorization Failed (Matrix not positive definite)" << std::endl;
    }

    std::free(L); std::free(D); std::free(Z); std::free(z); std::free(E);
    return info;
}

RtkSolver::RtkSolver(const ProcessOptions& options) : options_(options) {
}
// 计算卫星的方位角(Azimuth)和高度角(Elevation)
// 数学公式: 将 ECEF 坐标差转换到 ENU 坐标系
void RtkSolver::calculateAzEl(const double* sat_pos_xyz, const double* sta_pos_xyz, double& az, double& el) {
    double sta_blh[3];
    ecef2pos(sta_pos_xyz, sta_blh); // ECEF -> Lat/Lon/Hgt

    double dr[3] = { sat_pos_xyz[0] - sta_pos_xyz[0], sat_pos_xyz[1] - sta_pos_xyz[1], sat_pos_xyz[2] - sta_pos_xyz[2] };

    double sin_lat = sin(sta_blh[0]), cos_lat = cos(sta_blh[0]);
    double sin_lon = sin(sta_blh[1]), cos_lon = cos(sta_blh[1]);
    // 旋转矩阵 R (ECEF -> ENU)
    double enu[3];
    enu[0] = -sin_lon * dr[0] + cos_lon * dr[1];
    enu[1] = -sin_lat * cos_lon * dr[0] - sin_lat * sin_lon * dr[1] + cos_lat * dr[2];
    enu[2] = cos_lat * cos_lon * dr[0] + cos_lat * sin_lon * dr[1] + sin_lat * dr[2];

    az = atan2(enu[0], enu[1]);
    if (az < 0.0) az += 2.0 * PI;

    el = asin(enu[2] / std::sqrt(enu[0] * enu[0] + enu[1] * enu[1] + enu[2] * enu[2]));
}
// 选择共视卫星 (Common Satellites)
std::vector<RtkSolver::CommonSatData> RtkSolver::selectCommonSatellites(
    const EpochObservation& rover_obs, const EpochObservation& base_obs,
    const std::map<int, Ephemeris>& gps_eph, const std::map<int, Ephemeris>& bds_eph,
    const double* rover_approx_xyz)
{
    std::vector<CommonSatData> common_sats;
    double el_mask_rad = options_.elevation_mask_deg * PI / 180.0;

    for (const auto& r_sat_obs : rover_obs.satellites) {
        const SatelliteObservation* b_sat_obs_ptr = nullptr;
        for (const auto& b_sat_obs : base_obs.satellites) {
            if (r_sat_obs.prn == b_sat_obs.prn && r_sat_obs.system == b_sat_obs.system) {
                b_sat_obs_ptr = &b_sat_obs;
                break;
            }
        }
        if (!b_sat_obs_ptr) continue;
        const auto& b_sat_obs = *b_sat_obs_ptr;
        // 检查是否具备双频数据 (RTK 通常需要双频来构建宽巷或消电离层组合，或者增强模糊度固定)
        bool has_dual_freq = false;
        if (r_sat_obs.system == "GPS" &&
            r_sat_obs.pseudoranges.count(SignalType::GPS_L1) && r_sat_obs.pseudoranges.count(SignalType::GPS_L2) &&
            r_sat_obs.carrier_phases.count(SignalType::GPS_L1) && r_sat_obs.carrier_phases.count(SignalType::GPS_L2) &&
            b_sat_obs.pseudoranges.count(SignalType::GPS_L1) && b_sat_obs.pseudoranges.count(SignalType::GPS_L2) &&
            b_sat_obs.carrier_phases.count(SignalType::GPS_L1) && b_sat_obs.carrier_phases.count(SignalType::GPS_L2))
        {
            has_dual_freq = true;
        }
        else if (r_sat_obs.system == "BDS") {
            bool has_b1 = r_sat_obs.pseudoranges.count(SignalType::BDS_B1) && r_sat_obs.carrier_phases.count(SignalType::BDS_B1);

            bool has_b2 = r_sat_obs.pseudoranges.count(SignalType::BDS_B2) && r_sat_obs.carrier_phases.count(SignalType::BDS_B2);
            bool has_b3 = r_sat_obs.pseudoranges.count(SignalType::BDS_B3) && r_sat_obs.carrier_phases.count(SignalType::BDS_B3);

            bool base_has_b1 = b_sat_obs.pseudoranges.count(SignalType::BDS_B1);
            bool base_has_b2 = b_sat_obs.pseudoranges.count(SignalType::BDS_B2);
            bool base_has_b3 = b_sat_obs.pseudoranges.count(SignalType::BDS_B3);

            if (has_b1 && base_has_b1 && ((has_b2 && base_has_b2) || (has_b3 && base_has_b3))) {
                has_dual_freq = true;
            }
        }

        if (!has_dual_freq) continue;
        // 计算卫星位置 (涉及信号发射时刻计算)
        // t_trans = t_recv - P / c
        SatPosition sat_pos = { 0 };
        bool valid = false;
        double first_range = r_sat_obs.pseudoranges.begin()->second;

        if (r_sat_obs.system == "GPS") {
            auto it = gps_eph.find(r_sat_obs.prn);
            if (it != gps_eph.end()) {
                sat_pos = calculate_gps_position(it->second, rover_obs.sow, first_range);
                valid = true;
            }
        }
        else {
            auto it = bds_eph.find(r_sat_obs.prn);
            if (it != bds_eph.end()) {
                sat_pos = calculate_bds_position(it->second, rover_obs.sow, first_range);
                valid = true;
            }
        }

        if (!valid || !sat_pos.is_valid) continue;

        // 地球自转改正 (Sagnac Effect)
        // 由于信号传播过程中地球在旋转，需将卫星坐标旋转到信号接收时刻的坐标系
        // x_new = x * cos(wt) + y * sin(wt)
        // y_new = -x * sin(wt) + y * cos(wt)
        double omge = (r_sat_obs.system == "GPS") ? OMEGA_GPS : OMEGA_BDS;
        double dt = first_range / C_LIGHT;
        double x = sat_pos.x * cos(omge * dt) + sat_pos.y * sin(omge * dt);
        double y = -sat_pos.x * sin(omge * dt) + sat_pos.y * cos(omge * dt);
        sat_pos.x = x; sat_pos.y = y;

        // 计算方位角和仰角并应用高度角掩膜
        double az, el;
        double sat_xyz[3] = { sat_pos.x, sat_pos.y, sat_pos.z };
        calculateAzEl(sat_xyz, rover_approx_xyz, az, el);

        if (el >= el_mask_rad) {
            common_sats.push_back({ r_sat_obs.prn, r_sat_obs.system, sat_pos, &r_sat_obs, &b_sat_obs, az, el });
        }
    }
    return common_sats;
}

// 周跳探测 (Cycle Slip Detection)
// 方法：Geometry-Free (GF) 组合
// L_GF = L1 - (f1/f2)*L2 = lambda1 * N1 - lambda2 * N2 + I(1 - f1^2/f2^2)
// GF 组合消除了几何距离、钟差和对流层延迟，主要包含模糊度和电离层延迟。
// 如果历元间 GF 变化超过阈值，认为发生了周跳。
void RtkSolver::detectCycleSlips(std::vector<CommonSatData>& common_sats) {
    for (auto& sat : common_sats) {
        SignalType sig1 = SignalType::UNKNOWN;
        SignalType sig2 = SignalType::UNKNOWN;
        double f1 = 0.0, f2 = 0.0;

        if (sat.system == "GPS") {
            sig1 = SignalType::GPS_L1;
            sig2 = SignalType::GPS_L2;
            f1 = FREQ_GPS_L1;
            f2 = FREQ_GPS_L2;
        }
        else if (sat.system == "BDS") {
            sig1 = SignalType::BDS_B1;
            f1 = FREQ_BDS_B1;
            bool has_b3 = sat.rover_obs->carrier_phases.count(SignalType::BDS_B3) &&
                sat.base_obs->carrier_phases.count(SignalType::BDS_B3);
            bool has_b2 = sat.rover_obs->carrier_phases.count(SignalType::BDS_B2) &&
                sat.base_obs->carrier_phases.count(SignalType::BDS_B2);

            if (has_b3) {
                sig2 = SignalType::BDS_B3;
                f2 = FREQ_BDS_B3;
            }
            else if (has_b2) {
                sig2 = SignalType::BDS_B2;
                f2 = FREQ_BDS_B2;
            }
            else {
                continue; // 无法构成双频组合，跳过
            }
        }
        else {
            continue;
        }

        if (sat.rover_obs->carrier_phases.count(sig1) && sat.rover_obs->carrier_phases.count(sig2) &&
            sat.base_obs->carrier_phases.count(sig1) && sat.base_obs->carrier_phases.count(sig2))
        {
            double f_ratio = f1 / f2;
            double L1_rover = sat.rover_obs->carrier_phases.at(sig1);
            double L2_rover = sat.rover_obs->carrier_phases.at(sig2);
            double L1_base = sat.base_obs->carrier_phases.at(sig1);
            double L2_base = sat.base_obs->carrier_phases.at(sig2);

            // 计算 GF 组合
            double gf_rover = L1_rover - L2_rover * f_ratio;
            double gf_base = L1_base - L2_base * f_ratio;

            // 使用双差 GF 进一步减少误差影响
            double gf_dd = gf_rover - gf_base;
            double slip_threshold = (sat.system == "BDS") ? 0.5 : 0.15; // 阈值设置 (单位: 周)

            auto key = std::make_pair(sat.system, sat.prn);
            if (sat_statuses_.count(key) && sat_statuses_[key].gf_valid) {
                double delta_gf = gf_dd - sat_statuses_[key].gf_combo_prev;
                // 如果 GF 变化量超过阈值，标记周跳
                if (std::fabs(delta_gf) > slip_threshold) {
                    sat_statuses_[key].has_slip_L1 = true;
                    sat_statuses_[key].has_slip_L2 = true;
                    std::cout << "[RTK WARNING] Cycle Slip Detected for " << sat.system << sat.prn << std::endl;
                }
                else {
                    sat_statuses_[key].has_slip_L1 = false;
                    sat_statuses_[key].has_slip_L2 = false;
                }
            }
            sat_statuses_[key].gf_combo_prev = gf_dd;
            sat_statuses_[key].gf_valid = true;
        }
    }
}

// 构建双差观测方程 (Double Difference Equations)
// 核心数学模型:
// DD_P = rho_rb_jk + epsilon (伪距)
// DD_L = rho_rb_jk + lambda * DD_N + epsilon (载波相位)
// 线性化后:
// v = H * x - (Obs - Comp)
// 其中 H 是双差设计矩阵，包含单位向量差分
bool RtkSolver::buildDoubleDifferenceEquations(
    const std::vector<CommonSatData>& common_sats,
    const double* rover_approx_xyz,
    const double* base_xyz,
    std::vector<double>& L, // 观测值向量 (Obs - Comp)
    std::vector<double>& H, // 设计矩阵
    std::vector<double>& R) // 权重矩阵 (或协方差矩阵)
{
    std::vector<const CommonSatData*> gps_active;
    std::vector<const CommonSatData*> bds_active;

    for (const auto& sat : common_sats) {
        if (sat.system == "GPS") {
            gps_active.push_back(&sat);
        }
        else if (sat.system == "BDS") {
            bds_active.push_back(&sat);
        }
    }

    auto sort_sats = [](const CommonSatData* a, const CommonSatData* b) {
        return a->el > b->el;
        };
    std::sort(gps_active.begin(), gps_active.end(), sort_sats);
    std::sort(bds_active.begin(), bds_active.end(), sort_sats);

    bool use_gps = gps_active.size() >= 2;
    bool use_bds = bds_active.size() >= 2;

    if (!use_gps && !use_bds) return false;

    // 参数数量计算: 3个坐标参数 (dX, dY, dZ) + 双差模糊度参数
    int n_gps_dd = use_gps ? (gps_active.size() - 1) : 0;
    int n_bds_dd = use_bds ? (bds_active.size() - 1) : 0;

    int num_pos = 3;
    int num_amb_gps = n_gps_dd * 2; // L1 + L2
    int num_amb_bds = n_bds_dd * 2; // B1 + B2/B3

    int num_params = num_pos + num_amb_gps + num_amb_bds;

    // 观测方程数量: 每个非参考星贡献 4 个方程 (P1, P2, L1, L2)
    int n_obs_gps = n_gps_dd * 4;
    int n_obs_bds = n_bds_dd * 4;
    int num_obs = n_obs_gps + n_obs_bds;

    L.assign(num_obs, 0.0);
    H.assign(num_obs * num_params, 0.0);
    R.assign(num_obs * num_obs, 0.0);

    int row_offset = 0;
    int amb_offset = 3; // 模糊度参数从第4列开始
    double std_p = options_.pseudorange_std_dev;
    double std_l = options_.carrier_phase_std_dev;

    // Lambda 表达式：构建特定系统的双差方程
    auto build_system_dd = [&](const std::vector<const CommonSatData*>& sats, int n_dd, SignalType sig1_base) {
        const auto& ref = *sats[0]; // 参考星 (Reference)

        auto check_full_signal = [](const CommonSatData& s, SignalType sig) -> bool {
            return s.rover_obs->carrier_phases.count(sig) &&
                s.rover_obs->pseudoranges.count(sig) &&
                s.base_obs->carrier_phases.count(sig) &&
                s.base_obs->pseudoranges.count(sig);
            };

        bool ref_ok_base = check_full_signal(ref, sig1_base);
        bool ref_ok_l2 = check_full_signal(ref, SignalType::GPS_L2);
        bool ref_ok_b2 = check_full_signal(ref, SignalType::BDS_B2);
        bool ref_ok_b3 = check_full_signal(ref, SignalType::BDS_B3);

        if (!ref_ok_base) {
            return;
        }

        // 计算参考星的几何距离和单位向量 (Line-of-Sight vector)
        double d_ref_r = std::sqrt(pow(ref.sat_pos.x - rover_approx_xyz[0], 2) + pow(ref.sat_pos.y - rover_approx_xyz[1], 2) + pow(ref.sat_pos.z - rover_approx_xyz[2], 2));
        double d_ref_b = std::sqrt(pow(ref.sat_pos.x - base_xyz[0], 2) + pow(ref.sat_pos.y - base_xyz[1], 2) + pow(ref.sat_pos.z - base_xyz[2], 2));
        double u_ref[3] = { (ref.sat_pos.x - rover_approx_xyz[0]) / d_ref_r, (ref.sat_pos.y - rover_approx_xyz[1]) / d_ref_r, (ref.sat_pos.z - rover_approx_xyz[2]) / d_ref_r };

        // 遍历非参考星 (Rover Satellite)
        for (int i = 1; i < sats.size(); ++i) {
            const auto& sat = *sats[i];
            if (!check_full_signal(sat, sig1_base)) continue;

            SignalType sig1 = sig1_base;
            SignalType sig2 = SignalType::UNKNOWN;
            double freq1 = 0.0, freq2 = 0.0;

            if (ref.system == "GPS") {
                freq1 = FREQ_GPS_L1;
                if (ref_ok_l2 && check_full_signal(sat, SignalType::GPS_L2)) {
                    sig2 = SignalType::GPS_L2;
                    freq2 = FREQ_GPS_L2;
                }
            }
            else { // BDS
                freq1 = FREQ_BDS_B1;
                bool sat_ok_b3 = check_full_signal(sat, SignalType::BDS_B3);
                bool sat_ok_b2 = check_full_signal(sat, SignalType::BDS_B2);
                if (ref_ok_b3 && sat_ok_b3) {
                    sig2 = SignalType::BDS_B3;
                    freq2 = FREQ_BDS_B3;
                }
                else if (ref_ok_b2 && sat_ok_b2) {
                    sig2 = SignalType::BDS_B2;
                    freq2 = FREQ_BDS_B2;
                }
            }
            if (sig2 == SignalType::UNKNOWN) continue;

            double lam1 = C_LIGHT / freq1;
            double lam2 = C_LIGHT / freq2;

            // 计算非参考星的几何距离和单位向量
            double d_sat_r = std::sqrt(pow(sat.sat_pos.x - rover_approx_xyz[0], 2) + pow(sat.sat_pos.y - rover_approx_xyz[1], 2) + pow(sat.sat_pos.z - rover_approx_xyz[2], 2));
            double d_sat_b = std::sqrt(pow(sat.sat_pos.x - base_xyz[0], 2) + pow(sat.sat_pos.y - base_xyz[1], 2) + pow(sat.sat_pos.z - base_xyz[2], 2));
            double u_sat[3] = { (sat.sat_pos.x - rover_approx_xyz[0]) / d_sat_r, (sat.sat_pos.y - rover_approx_xyz[1]) / d_sat_r, (sat.sat_pos.z - rover_approx_xyz[2]) / d_sat_r };

            // 双差几何距离计算项 (Double Difference Geometric Range)
            // dd_geo = (r_sat_r - r_sat_b) - (r_ref_r - r_ref_b)
            double dd_geo = (d_sat_r - d_sat_b) - (d_ref_r - d_ref_b);

            // 设计矩阵 H 的几何部分 (单位向量差)
            // H_geo = - (u_sat - u_ref) = u_ref - u_sat
            double H_geo[3] = { u_ref[0] - u_sat[0], u_ref[1] - u_sat[1], u_ref[2] - u_sat[2] };

            // 计算双差观测值 (P1, P2, L1, L2)
            // Obs_DD = (Obs_rover_sat - Obs_base_sat) - (Obs_rover_ref - Obs_base_ref)
            double obs_P1 = (sat.rover_obs->pseudoranges.at(sig1) - sat.base_obs->pseudoranges.at(sig1)) -
                (ref.rover_obs->pseudoranges.at(sig1) - ref.base_obs->pseudoranges.at(sig1));

            double obs_P2 = (sat.rover_obs->pseudoranges.at(sig2) - sat.base_obs->pseudoranges.at(sig2)) -
                (ref.rover_obs->pseudoranges.at(sig2) - ref.base_obs->pseudoranges.at(sig2));

            double obs_L1 = (sat.rover_obs->carrier_phases.at(sig1) - sat.base_obs->carrier_phases.at(sig1)) -
                (ref.rover_obs->carrier_phases.at(sig1) - ref.base_obs->carrier_phases.at(sig1));

            double obs_L2 = (sat.rover_obs->carrier_phases.at(sig2) - sat.base_obs->carrier_phases.at(sig2)) -
                (ref.rover_obs->carrier_phases.at(sig2) - ref.base_obs->carrier_phases.at(sig2));

            int idx = i - 1; // 当前双差对的索引 (0 ~ n_dd-1)

            // 填充 P1 方程: v = Hx - (P_obs - P_computed)
            int r_p1 = row_offset + idx;
            L[r_p1] = obs_P1 - dd_geo;
            H[r_p1 * num_params + 0] = H_geo[0]; H[r_p1 * num_params + 1] = H_geo[1]; H[r_p1 * num_params + 2] = H_geo[2];
            // 随机模型: 高度角定权
            double sigma_p_dd = 2.0 * std::pow(std_p, 2) * (1 / std::sin(sat.el) + 1 / std::sin(ref.el));
            R[r_p1 * num_obs + r_p1] = sigma_p_dd;

            // 填充 P2 方程
            int r_p2 = row_offset + n_dd + idx;
            L[r_p2] = obs_P2 - dd_geo;
            H[r_p2 * num_params + 0] = H_geo[0]; H[r_p2 * num_params + 1] = H_geo[1]; H[r_p2 * num_params + 2] = H_geo[2];
            R[r_p2 * num_obs + r_p2] = sigma_p_dd;

            // 填充 L1 方程: L_obs * lambda = rho + lambda * N
            // 注意: 代码中 obs_L1 是周数，所以要乘波长 lam1 转为距离单位
            // 模糊度参数 N 对应的系数是波长 lambda
            int r_l1 = row_offset + 2 * n_dd + idx;
            L[r_l1] = obs_L1 * lam1 - dd_geo;
            H[r_l1 * num_params + 0] = H_geo[0]; H[r_l1 * num_params + 1] = H_geo[1]; H[r_l1 * num_params + 2] = H_geo[2];
            H[r_l1 * num_params + amb_offset + idx] = lam1; // 模糊度系数
            double sigma_l_dd = 2.0 * std::pow(std_l, 2) * (1 / std::sin(sat.el) + 1 / std::sin(ref.el));
            R[r_l1 * num_obs + r_l1] = sigma_l_dd;

            // 填充 L2 方程
            int r_l2 = row_offset + 3 * n_dd + idx;
            L[r_l2] = obs_L2 * lam2 - dd_geo;
            H[r_l2 * num_params + 0] = H_geo[0]; H[r_l2 * num_params + 1] = H_geo[1]; H[r_l2 * num_params + 2] = H_geo[2];
            H[r_l2 * num_params + amb_offset + n_dd + idx] = lam2; // 模糊度系数
            R[r_l2 * num_obs + r_l2] = sigma_l_dd;
        }
        row_offset += 4 * n_dd;
        amb_offset += 2 * n_dd;
        };

    if (use_gps) build_system_dd(gps_active, n_gps_dd, SignalType::GPS_L1);
    if (use_bds) build_system_dd(bds_active, n_bds_dd, SignalType::BDS_B1);

    return true;
}

// 最小二乘估计 (Least Squares Estimation)
// 求解模型: y = Hx + v, v ~ N(0, R)
// 正规方程: (H^T R^{-1} H) x = H^T R^{-1} y
bool RtkSolver::estimateParametersLSQ(const std::vector<double>& L,
    const std::vector<double>& H,
    const std::vector<double>& R,
    std::vector<double>& x_hat,
    std::vector<double>& N_inv) // 返回协方差矩阵 (H^T W H)^-1
{
    int n_obs = L.size();
    int n_params = H.size() / n_obs;
    if (n_obs == 0 || n_params == 0) return false;

    // 1. 计算权重矩阵 W = R^{-1}
    std::vector<double> W(n_obs);
    for (int i = 0; i < n_obs; ++i) {
        if (R[i * n_obs + i] < 1e-9) return false;
        W[i] = 1.0 / R[i * n_obs + i];
    }

    // 2. 累加法矩阵 N = H^T * W * H
    std::vector<double> HTW(n_params * n_obs);
    for (int i = 0; i < n_params; i++) {
        for (int j = 0; j < n_obs; j++) {
            HTW[i * n_obs + j] = H[j * n_params + i] * W[j];
        }
    }

    std::vector<double> N(n_params * n_params, 0.0);
    std::vector<double> HT(n_params * n_obs);
    matrix_transpose(n_obs, n_params, H.data(), HT.data());

    for (int i = 0; i < n_params; i++) {
        for (int j = 0; j < n_params; j++) {
            double sum = 0.0;
            for (int k = 0; k < n_obs; k++) {
                sum += HT[i * n_obs + k] * W[k] * H[k * n_params + j];
            }
            N[i * n_params + j] = sum;
        }
    }

    // 3. 计算 N 的逆 (协方差矩阵 Q_xx)
    N_inv.assign(n_params * n_params, 0.0);
    if (matrix_inv(n_params, N.data(), N_inv.data()) != 0) return false;

    // 4. 计算 U = H^T * W * L
    std::vector<double> U(n_params, 0.0);
    for (int i = 0; i < n_params; i++) {
        double sum = 0.0;
        for (int k = 0; k < n_obs; k++) {
            sum += HT[i * n_obs + k] * W[k] * L[k];
        }
        U[i] = sum;
    }

    // 5. 求解 x = N^{-1} * U
    x_hat.assign(n_params, 0.0);
    matrix_multiply(n_params, n_params, 1, N_inv.data(), U.data(), x_hat.data());

    return true;
}

// 模糊度解算与固定 (Ambiguity Resolution)
// 输入: 浮点模糊度 float_amb, 协方差 P_amb
// 输出: 固定整数模糊度 fixed_amb
bool RtkSolver::resolveAmbiguities(const std::vector<double>& float_amb,
    const std::vector<double>& P_amb,
    std::vector<double>& fixed_amb)
{
    int num_amb = float_amb.size();
    if (num_amb == 0) return false;

    std::vector<double> P_amb_copy = P_amb;
    // 确保对称性
    for (int i = 0; i < num_amb; ++i) {
        for (int j = i + 1; j < num_amb; ++j) {
            double val = (P_amb_copy[i * num_amb + j] + P_amb_copy[j * num_amb + i]) * 0.5;
            P_amb_copy[i * num_amb + j] = val;
            P_amb_copy[j * num_amb + i] = val;
        }
    }

    bool lambda_success = false;
    int m = 2; // 搜索前2个最优解
    std::vector<double> F(num_amb * m); // 存储搜索到的整数向量
    std::vector<double> s(m); // 存储对应的残差平方和

    // 尝试正则化 (Regularization)，防止 Q 矩阵病态导致分解失败
    std::vector<double> reg_steps = { 0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2 };

    for (double reg : reg_steps) {
        std::vector<double> P_amb_reg = P_amb_copy;
        if (reg > 0.0) {
            for (int i = 0; i < num_amb; i++) P_amb_reg[i * num_amb + i] += reg;
        }

        std::fill(F.begin(), F.end(), 0.0);
        std::fill(s.begin(), s.end(), 0.0);

        int info = lambda_search(num_amb, m, float_amb.data(), P_amb_reg.data(), F.data(), s.data());

        if (info == 0) {
            lambda_success = true;
            if (reg > 0.0) std::cout << "[LAMBDA Warning] Succeeded with regularization: " << reg << std::endl;
            break;
        }
    }

    if (!lambda_success) {
        std::cout << "[LAMBDA Fail] Search failed even after regularization." << std::endl;
        last_ratio_ = 0.0;
        return false;
    }

    // Ratio Test: 检验最优解与次优解的区分度
    // Ratio = s[1] / s[0] > Threshold
    double ratio = 0.0;
    if (s[0] > 1e-15) {
        ratio = s[1] / s[0];
    }
    last_ratio_ = ratio;

    std::cout << "[LAMBDA Ratio] Best Dist(s[0]): " << s[0]
        << ", 2nd Dist(s[1]): " << s[1]
        << " | Ratio: " << ratio
        << " / Thresh: " << options_.ratio_threshold << std::endl;

    if (ratio > options_.ratio_threshold) {
        fixed_amb.assign(F.begin(), F.begin() + num_amb); // 接受最优整数解
        // ... [打印固定解] ...
        std::cout << " -> FIXED Integers: ";
        for (double v : fixed_amb) std::cout << (long long)std::round(v) << " ";
        std::cout << std::endl;

        return true;
    }

    std::cout << " -> Ratio Test FAILED." << std::endl;
    return false;
}

// 应用固定解更新位置 (Apply Fixed Solution)
// 数学原理:
// 已知浮点解 [b_float, a_float] 和协方差 Q
// b_fixed = b_float - Q_ba * Q_aa^{-1} * (a_float - a_fixed)
bool RtkSolver::applyFixedSolution(const std::vector<double>& N_inv,
    const std::vector<double>& float_amb,
    const std::vector<double>& fixed_amb,
    PositionSolution& solution)
{
    int num_params = float_states_.size();
    int num_amb = float_amb.size();

    if (num_amb == 0 || N_inv.empty()) return false;

    // 提取位置与模糊度的协方差矩阵 Q_ba (3 x num_amb)
    std::vector<double> Q_ba(3 * num_amb);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < num_amb; ++j) {
            Q_ba[i * num_amb + j] = N_inv[i * num_params + (3 + j)];
        }
    }

    // 提取模糊度自身的协方差矩阵 Q_aa (num_amb x num_amb)
    std::vector<double> P_amb(num_amb * num_amb);
    for (int i = 0; i < num_amb; ++i) {
        for (int j = 0; j < num_amb; ++j) {
            P_amb[i * num_amb + j] = N_inv[(3 + i) * num_params + (3 + j)];
        }
    }

    // 计算 Q_aa 的逆
    std::vector<double> P_amb_inv(num_amb * num_amb);
    if (matrix_inv(num_amb, P_amb.data(), P_amb_inv.data()) != 0) {
        std::cerr << "[RTK ERROR] Failed to invert P_amb for coordinate update." << std::endl;
        return false;
    }
    // 计算修正量 correction = Q_ba * Q_aa^{-1} * (float - fixed)
    std::vector<double> amb_diff(num_amb);
    for (int i = 0; i < num_amb; ++i) amb_diff[i] = float_amb[i] - fixed_amb[i];
    std::vector<double> tmp(num_amb, 0.0);
    matrix_multiply(num_amb, num_amb, 1, P_amb_inv.data(), amb_diff.data(), tmp.data());
    std::vector<double> correction(3, 0.0);
    matrix_multiply(3, num_amb, 1, Q_ba.data(), tmp.data(), correction.data());
    solution.x -= correction[0];
    solution.y -= correction[1];
    solution.z -= correction[2];
    return true;
}

// RTK 处理历元主入口
RTKStatus RtkSolver::processEpoch(const EpochObservation& rover_obs,
    const EpochObservation& base_obs,
    const std::map<int, Ephemeris>& gps_eph,
    const std::map<int, Ephemeris>& bds_eph,
    const double* base_xyz,
    PositionSolution& solution)
{
    // 1. 初始化 (使用 SPP 结果作为近似坐标)
    double rover_approx_xyz[3] = { solution.x, solution.y, solution.z };

    // 2. 选择共视卫星并计算卫星位置
    auto common_sats = selectCommonSatellites(rover_obs, base_obs, gps_eph, bds_eph, rover_approx_xyz);

    // 3. 探测周跳
    detectCycleSlips(common_sats);

    int total_sats = common_sats.size();
    if (total_sats < 5) return RTKStatus::NONE;

    // 4. 构建双差方程 (H, L, R)
    std::vector<double> L, H, R;
    if (!buildDoubleDifferenceEquations(common_sats, rover_approx_xyz, base_xyz, L, H, R)) {
        return RTKStatus::NONE;
    }

    // 5. 最小二乘求解浮点解 (Float Solution)
    int num_params = H.size() / L.size();
    int num_obs = L.size();
    int num_amb = num_params - 3;

    std::vector<double> x_hat, N_inv;
    if (!estimateParametersLSQ(L, H, R, x_hat, N_inv)) return RTKStatus::FLOAT;

    // 更新状态 (叠加增量)
    solution.x += x_hat[0];
    solution.y += x_hat[1];
    solution.z += x_hat[2];
    solution.num_sats = total_sats;

    float_states_ = x_hat;
    state_covariance_ = N_inv;

    if (num_amb == 0) {
        last_ratio_ = 0.0;
        return RTKStatus::FLOAT;
    }

    // 6. 提取浮点模糊度及其协方差
    std::vector<double> float_amb(num_amb);
    std::vector<double> P_amb(num_amb * num_amb);
    for (int i = 0; i < num_amb; ++i) float_amb[i] = x_hat[3 + i];
    for (int i = 0; i < num_amb; ++i) {
        for (int j = 0; j < num_amb; ++j) {
            P_amb[i * num_amb + j] = N_inv[(3 + i) * num_params + (3 + j)];
        }
    }

    // 7. 模糊度固定 (Fixed Solution)
    std::vector<double> fixed_amb;
    if (resolveAmbiguities(float_amb, P_amb, fixed_amb)) {

        if (applyFixedSolution(N_inv, float_amb, fixed_amb, solution)) {
            return RTKStatus::FIX;
        }
    }

    return RTKStatus::FLOAT;
}

RTKStatus perform_rtk(const EpochObservation& rover_obs,
    const EpochObservation& base_obs,
    const std::map<int, Ephemeris>& gps_eph,
    const std::map<int, Ephemeris>& bds_eph,
    const double* base_xyz,
    PositionSolution& solution)
{
    static RtkSolver solver;
    return solver.processEpoch(rover_obs, base_obs, gps_eph, bds_eph, base_xyz, solution);
}