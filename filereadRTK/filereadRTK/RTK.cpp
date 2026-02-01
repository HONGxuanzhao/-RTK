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
extern int matrix_inv(int n, const double* a, double* inv_a);
extern void matrix_transpose(int m, int n, const double* a, double* at);
extern void matrix_multiply(int m, int n, int p, const double* a, const double* b, double* c);
extern void ecef2pos(const double* r, double* pos); // ECEF 转 BLH
/**
 * @brief 调试打印矩阵
 */
static void mat_print(const double* A, int n, int m, const char* label) {
    std::cout << "[" << label << "] " << n << "x" << m << ":" << std::endl;
    for (int i = 0; i < n; i++) {
        std::cout << "  ";
        for (int j = 0; j < m; j++) {
            // 假设矩阵存储为列优先 (Column-Major) A[i + j*n] 
            // 或者根据代码上下文如果是行优先，请调整索引。
            // 根据提供的代码 context (RTKLIB 风格通常是列优先), 这里按 A[i + j*n] 打印
            std::cout << std::fixed << std::setprecision(4) << std::setw(10) << A[i + j * n] << " ";
        }
        std::cout << std::endl;
    }
    std::cout << std::endl;
}
#define LOOPMAX     500000           /* maximum count of search loop */
#define SGN(x)      ((x)<=0.0?-1.0:1.0)
#define ROUND(x)    (floor((x)+0.5))
#define SWAP(x,y)   do {double tmp_; tmp_=x; x=y; y=tmp_;} while (0)
/* new matrix (C-style allocation) */
static double* mat_new(int n, int m) {
    double* p;
    if (n <= 0 || m <= 0) return NULL;
    if (!(p = (double*)std::malloc(sizeof(double) * n * m))) {
        return NULL;
    }
    return p;
}

/* zero matrix (C-style allocation) */
static double* zeros(int n, int m) {
    double* p;
    if (n <= 0 || m <= 0) return NULL;
    if (!(p = (double*)std::calloc(n * m, sizeof(double)))) {
        return NULL;
    }
    return p;
}

/* identity matrix (C-style allocation) */
static double* eye(int n) {
    double* p;
    int i;
    if ((p = zeros(n, n))) for (i = 0; i < n; i++) p[i + i * n] = 1.0;
    return p;
}

/* copy matrix */
static void matcpy(double* A, const double* B, int n, int m) {
    memcpy(A, B, sizeof(double) * n * m);
}

/* multiply matrix (C = alpha*A*B + beta*C) */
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

/* inverse of matrix (Calls external matrix_inv) */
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

/* solve linear equation (X = A^-1 * Y) -> calls matinv */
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

/* LD factorization (Q=L'*diag(D)*L) */
static int LD(int n, const double* Q, double* L, double* D) {
    int i, j, k, info = 0;
    double a, * A = mat_new(n, n);
    if (!A) return -1;

    matcpy(A, Q, n, n);
    for (i = n - 1; i >= 0; i--) {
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
/* integer gauss transformation */
static void gauss(int n, double* L, double* Z, int i, int j) {
    int k, mu;
    if ((mu = (int)ROUND(L[i + j * n])) != 0) {
        for (k = i; k < n; k++) L[k + n * j] -= (double)mu * L[k + i * n];
        for (k = 0; k < n; k++) Z[k + n * j] -= (double)mu * Z[k + i * n];
    }
}

/* permutations */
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

/* lambda reduction */
static void reduction(int n, double* L, double* D, double* Z) {
    int i, j, k;
    double del;
    j = n - 2; k = n - 2;
    while (j >= 0) {
        if (j <= k) for (i = j + 1; i < n; i++) gauss(n, L, Z, i, j);
        del = D[j] + L[j + 1 + j * n] * L[j + 1 + j * n] * D[j + 1];
        if (del + 1E-6 < D[j + 1]) {
            perm(n, L, D, j, del, Z);
            k = j; j = n - 2;
        }
        else j--;
    }
}

/* modified lambda (mlambda) search */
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
        newdist = dist[k] + y * y / D[k];
        if (newdist < maxdist) {
            if (k != 0) {
                dist[--k] = newdist;
                for (i = 0; i <= k; i++)
                    S[k + i * n] = S[k + 1 + i * n] + (z[k + 1] - zb[k + 1]) * L[k + 1 + i * n];
                zb[k] = zs[k] + S[k + k * n];
                z[k] = ROUND(zb[k]); y = zb[k] - z[k]; step[k] = SGN(y);
            }
            else {
                // --- [DEBUG] 打印找到的候选解 ---
                // std::cout << "[LAMBDA Search] Found Candidate. Dist: " << newdist << std::endl;

                if (nn < m) {
                    if (nn == 0 || newdist > s[imax]) imax = nn;
                    for (i = 0; i < n; i++) zn[i + nn * n] = z[i];
                    s[nn++] = newdist;
                }
                else {
                    if (newdist < s[imax]) {
                        for (i = 0; i < n; i++) zn[i + imax * n] = z[i];
                        s[imax] = newdist;
                        for (i = imax = 0; i < m; i++) if (s[imax] < s[i]) imax = i;
                    }
                    maxdist = s[imax];
                }
                z[0] += step[0]; y = zb[0] - z[0]; step[0] = -step[0] - SGN(step[0]);
            }
        }
        else {
            if (k == n - 1) break;
            else {
                k++;
                z[k] += step[k]; y = zb[k] - z[k]; step[k] = -step[k] - SGN(step[k]);
            }
        }
    }
    for (i = 0; i < m - 1; i++) { /* sort by s */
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

/* lambda interface */
// 替换 RTK.cpp 中的 lambda_search 函数

static int lambda_search(int n, int m, const double* a, const double* Q, double* F, double* s) {
    int info;
    double* L, * D, * Z, * z, * E;

    if (n <= 0 || m <= 0) return -1;

    L = zeros(n, n); D = mat_new(n, 1); Z = eye(n); z = mat_new(n, 1); E = mat_new(n, m);

    if (!L || !D || !Z || !z || !E) {
        std::free(L); std::free(D); std::free(Z); std::free(z); std::free(E);
        return -1;
    }

    /* LD factorization */
    if (!(info = LD(n, Q, L, D))) {
        /* lambda reduction */
        reduction(n, L, D, Z);

        // --- [DEBUG] 打印降相关后的信息 ---
         //std::cout << "--- LAMBDA Reduction Info ---" << std::endl;
         //mat_print(Z, n, n, "Z Transform Matrix");
        // mat_print(D, n, 1, "Decorrelated D (Variances)"); 
        // 注意: 如果 D 中元素非常小或者差异极大，说明模糊度精度很高或病态

        matmul_local("TN", n, 1, n, 1.0, Z, a, 0.0, z);

        /* mlambda search */
        if (!(info = search(n, m, L, D, z, E, s))) {
            // 搜索成功，逆变换回原始空间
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
/**
 * @brief 计算方位角和高度角
 */
void RtkSolver::calculateAzEl(const double* sat_pos_xyz, const double* sta_pos_xyz, double& az, double& el) {
    double sta_blh[3];
    ecef2pos(sta_pos_xyz, sta_blh);

    double dr[3] = { sat_pos_xyz[0] - sta_pos_xyz[0], sat_pos_xyz[1] - sta_pos_xyz[1], sat_pos_xyz[2] - sta_pos_xyz[2] };

    double sin_lat = sin(sta_blh[0]), cos_lat = cos(sta_blh[0]);
    double sin_lon = sin(sta_blh[1]), cos_lon = cos(sta_blh[1]);

    double enu[3];
    // E (East)
    enu[0] = -sin_lon * dr[0] + cos_lon * dr[1];
    // N (North)
    enu[1] = -sin_lat * cos_lon * dr[0] - sin_lat * sin_lon * dr[1] + cos_lat * dr[2];
    // U (Up)
    enu[2] = cos_lat * cos_lon * dr[0] + cos_lat * sin_lon * dr[1] + sin_lat * dr[2];

    az = atan2(enu[0], enu[1]);
    if (az < 0.0) az += 2.0 * PI;

    el = asin(enu[2] / std::sqrt(enu[0] * enu[0] + enu[1] * enu[1] + enu[2] * enu[2]));
}


/**
 * @brief 选择共视卫星 (双频且满足高度角掩膜)
 */
std::vector<RtkSolver::CommonSatData> RtkSolver::selectCommonSatellites(
    const EpochObservation& rover_obs, const EpochObservation& base_obs,
    const std::map<int, Ephemeris>& gps_eph, const std::map<int, Ephemeris>& bds_eph,
    const double* rover_approx_xyz)
{
    std::vector<CommonSatData> common_sats;
    double el_mask_rad = options_.elevation_mask_deg * PI / 180.0;

    for (const auto& r_sat_obs : rover_obs.satellites) {

        if (r_sat_obs.system == "BDS") {
            if ((r_sat_obs.prn >= 1 && r_sat_obs.prn <= 5) || (r_sat_obs.prn >= 59 && r_sat_obs.prn <= 63)) {
                continue;
            }
        }













        //if (r_sat_obs.system == "GPS") continue;

       // if (r_sat_obs.system == "BDS" && r_sat_obs.prn <= 18) continue;

        // 1. 查找基站是否有相同的卫星观测
        const SatelliteObservation* b_sat_obs_ptr = nullptr;
        for (const auto& b_sat_obs : base_obs.satellites) {
            if (r_sat_obs.prn == b_sat_obs.prn && r_sat_obs.system == b_sat_obs.system) {
                b_sat_obs_ptr = &b_sat_obs;
                break;
            }
        }
        if (!b_sat_obs_ptr) continue;

        const auto& b_sat_obs = *b_sat_obs_ptr;

        // 2. 检查双频伪距和载波相位观测是否完整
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

            // 检查是否有 B2 或 B3
            bool has_b2 = r_sat_obs.pseudoranges.count(SignalType::BDS_B2) && r_sat_obs.carrier_phases.count(SignalType::BDS_B2);
            bool has_b3 = r_sat_obs.pseudoranges.count(SignalType::BDS_B3) && r_sat_obs.carrier_phases.count(SignalType::BDS_B3);

            // 基站也要有对应的信号
            bool base_has_b1 = b_sat_obs.pseudoranges.count(SignalType::BDS_B1);
            bool base_has_b2 = b_sat_obs.pseudoranges.count(SignalType::BDS_B2);
            bool base_has_b3 = b_sat_obs.pseudoranges.count(SignalType::BDS_B3);

            // 只要有 (B1+B2) 或 (B1+B3) 均可
            if (has_b1 && base_has_b1 && ((has_b2 && base_has_b2) || (has_b3 && base_has_b3))) {
                has_dual_freq = true;
            }
        }

        if (!has_dual_freq) continue;

        // 3. 计算卫星位置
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
        else { // BDS
            auto it = bds_eph.find(r_sat_obs.prn);
            if (it != bds_eph.end()) {
                sat_pos = calculate_bds_position(it->second, rover_obs.sow, first_range);
                valid = true;
            }
        }

        if (!valid || !sat_pos.is_valid) continue;
      
        // 4. 地球自转校正
        double omge = (r_sat_obs.system == "GPS") ? OMEGA_GPS : OMEGA_BDS;
        double dt = first_range / C_LIGHT;
        double x = sat_pos.x * cos(omge * dt) + sat_pos.y * sin(omge * dt);
        double y = -sat_pos.x * sin(omge * dt) + sat_pos.y * cos(omge * dt);
        sat_pos.x = x; sat_pos.y = y;

        // 5. 高度角过滤
        double az, el;
        double sat_xyz[3] = { sat_pos.x, sat_pos.y, sat_pos.z };
        calculateAzEl(sat_xyz, rover_approx_xyz, az, el);

        if (el >= el_mask_rad) {
            common_sats.push_back({ r_sat_obs.prn, r_sat_obs.system, sat_pos, &r_sat_obs, &b_sat_obs, az, el });
        }
    }
    return common_sats;
}

/**
 * @brief 周跳检测 (GF 组合 - 几何无关)
 */
void RtkSolver::detectCycleSlips(std::vector<CommonSatData>& common_sats) {
    for (auto& sat : common_sats) {

        SignalType sig1, sig2;
        double f1, f2;

        if (sat.system == "GPS") {
            sig1 = SignalType::GPS_L1; f1 = FREQ_GPS_L1;
            sig2 = SignalType::GPS_L2; f2 = FREQ_GPS_L2;
        }
        else { // BDS
            sig1 = SignalType::BDS_B1; f1 = FREQ_BDS_B1;

            // [修复]：动态判断是 B2 还是 B3，而不是强制读取 B2
            // 优先检查 B3 (因为 selectCommonSatellites 中可能有 B1+B3 的组合)
            bool has_b3_rover = sat.rover_obs->carrier_phases.count(SignalType::BDS_B3);
            bool has_b3_base = sat.base_obs->carrier_phases.count(SignalType::BDS_B3);

            if (has_b3_rover && has_b3_base) {
                sig2 = SignalType::BDS_B3; f2 = FREQ_BDS_B3;
            }
            else {
                sig2 = SignalType::BDS_B2; f2 = FREQ_BDS_B2;
            }
        }

        // [修复]：在调用 .at() 之前进行严格的安全检查
        if (!sat.rover_obs->carrier_phases.count(sig1) || !sat.rover_obs->carrier_phases.count(sig2) ||
            !sat.base_obs->carrier_phases.count(sig1) || !sat.base_obs->carrier_phases.count(sig2)) {
            continue; // 如果缺数据，跳过此卫星的周跳检测
        }

        double f_ratio = f1 / f2;

        double L1_rover = sat.rover_obs->carrier_phases.at(sig1);
        double L2_rover = sat.rover_obs->carrier_phases.at(sig2);
        double L1_base = sat.base_obs->carrier_phases.at(sig1);
        double L2_base = sat.base_obs->carrier_phases.at(sig2);

        // 几何无关组合 GF = L1 - L2 * (f1/f2) (cycles)
        double gf_rover = L1_rover - L2_rover * f_ratio;
        double gf_base = L1_base - L2_base * f_ratio;

        // 计算单差 GF 序列 (载波相位单差 GF)
        double gf_dd = gf_rover - gf_base;
        double slip_threshold = (sat.system == "BDS") ? 0.5 : 0.15; // BDS放宽到0.5周

        // 检测跳变
        auto key = std::make_pair(sat.system, sat.prn);
        if (sat_statuses_.count(key) && sat_statuses_[key].gf_valid) {
            double delta_gf = gf_dd - sat_statuses_[key].gf_combo_prev;
            if (std::fabs(delta_gf) > slip_threshold) {
                sat_statuses_[key].has_slip_L1 = true;
                sat_statuses_[key].has_slip_L2 = true;
                // std::cout << "[RTK WARNING] Cycle Slip Detected for " << sat.system << sat.prn << std::endl;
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
/**
 * @brief [实现] 构建双差观测方程和权矩阵 (从 processEpoch 拆分)
 *
 * @param common_sats 共同可见卫星数据
 * @param rover_approx_xyz 流动站概略坐标
 * @param base_xyz 基站坐标
 * @param L 观测向量
 * @param H 设计矩阵
 * @param R 权矩阵 (对角线元素)
 * @return true 成功构建矩阵, false 失败 (卫星不足)
 */
 /**
  * @brief [修正版] 构建双差观测方程
  * 核心修复：分离 BDS-2 和 BDS-3，防止跨代双差导致的偏差
  */
bool RtkSolver::buildDoubleDifferenceEquations(
    const std::vector<CommonSatData>& common_sats,
    const double* rover_approx_xyz,
    const double* base_xyz,
    std::vector<double>& L,
    std::vector<double>& H,
    std::vector<double>& R)
{
    // 1. 分类卫星
    std::vector<const CommonSatData*> gps_active;
    std::vector<const CommonSatData*> bds2_active; // PRN 1-18
    std::vector<const CommonSatData*> bds3_active; // PRN > 18

    for (const auto& sat : common_sats) {
        if (sat.system == "GPS") gps_active.push_back(&sat);
        else if (sat.system == "BDS") {
            if (sat.prn <= 18) bds2_active.push_back(&sat);
            else bds3_active.push_back(&sat);
        }
    }

    // 2. 排序 (高度角)
    auto sort_sats = [](const CommonSatData* a, const CommonSatData* b) { return a->el > b->el; };
    std::sort(gps_active.begin(), gps_active.end(), sort_sats);
    std::sort(bds2_active.begin(), bds2_active.end(), sort_sats);
    std::sort(bds3_active.begin(), bds3_active.end(), sort_sats);

    // 3. 检查可用性
    bool use_gps = gps_active.size() >= 2;
    bool use_bds2 = bds2_active.size() >= 2;
    bool use_bds3 = bds3_active.size() >= 2;

    if (!use_gps && !use_bds2 && !use_bds3) return false;

    // 4. 计算总维度
    int n_gps_dd = use_gps ? (gps_active.size() - 1) : 0;
    int n_bds2_dd = use_bds2 ? (bds2_active.size() - 1) : 0;
    int n_bds3_dd = use_bds3 ? (bds3_active.size() - 1) : 0;

    int num_params = 3 + n_gps_dd * 2 + n_bds2_dd * 2 + n_bds3_dd * 2;
    int num_obs = (n_gps_dd + n_bds2_dd + n_bds3_dd) * 4;

    L.assign(num_obs, 0.0);
    H.assign(num_obs * num_params, 0.0);
    R.assign(num_obs * num_obs, 0.0);

    int row_offset = 0;
    int amb_offset = 3;
    double std_p = options_.pseudorange_std_dev;
    double std_l = options_.carrier_phase_std_dev;

    // --- 通用 Lambda: 自动判断第二频率 ---
// --- 通用 Lambda: 自动判断第二频率 ---
    auto build_system_dd = [&](const std::vector<const CommonSatData*>& sats, int n_dd, SignalType sig1) {
        const auto& ref = *sats[0];

        // 自动判断该组卫星使用的第二频率信号 (优先查 B3, 没有则查 B2)
        SignalType sig2 = SignalType::UNKNOWN;
        double freq2 = 0.0;

        // 检查参考星是否有 B3 (同时检查 Phase 和 Range)
        if (ref.rover_obs->carrier_phases.count(SignalType::BDS_B3)) {
            sig2 = SignalType::BDS_B3;
            freq2 = FREQ_BDS_B3;
        }
        // 否则检查是否有 B2
        else if (ref.rover_obs->carrier_phases.count(SignalType::BDS_B2)) {
            sig2 = SignalType::BDS_B2;
            freq2 = FREQ_BDS_B2;
        }
        // GPS 处理
        if (ref.system == "GPS") {
            sig2 = SignalType::GPS_L2;
            freq2 = FREQ_GPS_L2;
        }

        if (sig2 == SignalType::UNKNOWN) return; // 异常保护

        // [修复]：确保参考星的所有必要数据都存在
        if (!ref.rover_obs->pseudoranges.count(sig1) || !ref.base_obs->pseudoranges.count(sig1) ||
            !ref.rover_obs->pseudoranges.count(sig2) || !ref.base_obs->pseudoranges.count(sig2) ||
            !ref.rover_obs->carrier_phases.count(sig1) || !ref.base_obs->carrier_phases.count(sig1) ||
            !ref.rover_obs->carrier_phases.count(sig2) || !ref.base_obs->carrier_phases.count(sig2)) {
            return;
        }

        double freq1 = (ref.system == "GPS") ? FREQ_GPS_L1 : FREQ_BDS_B1;
        double lam1 = C_LIGHT / freq1;
        double lam2 = C_LIGHT / freq2;

        // 几何距离计算 (参考星)
        double d_ref_r = std::sqrt(pow(ref.sat_pos.x - rover_approx_xyz[0], 2) + pow(ref.sat_pos.y - rover_approx_xyz[1], 2) + pow(ref.sat_pos.z - rover_approx_xyz[2], 2));
        double d_ref_b = std::sqrt(pow(ref.sat_pos.x - base_xyz[0], 2) + pow(ref.sat_pos.y - base_xyz[1], 2) + pow(ref.sat_pos.z - base_xyz[2], 2));
        double u_ref[3] = { (ref.sat_pos.x - rover_approx_xyz[0]) / d_ref_r, (ref.sat_pos.y - rover_approx_xyz[1]) / d_ref_r, (ref.sat_pos.z - rover_approx_xyz[2]) / d_ref_r };

        for (int i = 1; i < sats.size(); ++i) {
            const auto& sat = *sats[i];

            // [修复]：全面检查当前卫星的所有数据是否存在 (Rover/Base, Phase/Range, Sig1/Sig2)
            // 只要缺少任意一项，就跳过这颗卫星，防止 .at() 崩溃
            if (!sat.rover_obs->carrier_phases.count(sig1) || !sat.base_obs->carrier_phases.count(sig1) ||
                !sat.rover_obs->carrier_phases.count(sig2) || !sat.base_obs->carrier_phases.count(sig2) ||
                !sat.rover_obs->pseudoranges.count(sig1) || !sat.base_obs->pseudoranges.count(sig1) ||
                !sat.rover_obs->pseudoranges.count(sig2) || !sat.base_obs->pseudoranges.count(sig2)) {
                continue;
            }

            double d_sat_r = std::sqrt(pow(sat.sat_pos.x - rover_approx_xyz[0], 2) + pow(sat.sat_pos.y - rover_approx_xyz[1], 2) + pow(sat.sat_pos.z - rover_approx_xyz[2], 2));
            double d_sat_b = std::sqrt(pow(sat.sat_pos.x - base_xyz[0], 2) + pow(sat.sat_pos.y - base_xyz[1], 2) + pow(sat.sat_pos.z - base_xyz[2], 2));
            double u_sat[3] = { (sat.sat_pos.x - rover_approx_xyz[0]) / d_sat_r, (sat.sat_pos.y - rover_approx_xyz[1]) / d_sat_r, (sat.sat_pos.z - rover_approx_xyz[2]) / d_sat_r };

            double dd_geo = (d_sat_r - d_sat_b) - (d_ref_r - d_ref_b);
            double H_geo[3] = { u_ref[0] - u_sat[0], u_ref[1] - u_sat[1], u_ref[2] - u_sat[2] };

            // 构建双差观测值
            double obs_P1 = (sat.rover_obs->pseudoranges.at(sig1) - sat.base_obs->pseudoranges.at(sig1)) -
                (ref.rover_obs->pseudoranges.at(sig1) - ref.base_obs->pseudoranges.at(sig1));
            double obs_P2 = (sat.rover_obs->pseudoranges.at(sig2) - sat.base_obs->pseudoranges.at(sig2)) -
                (ref.rover_obs->pseudoranges.at(sig2) - ref.base_obs->pseudoranges.at(sig2));
            double obs_L1 = (sat.rover_obs->carrier_phases.at(sig1) - sat.base_obs->carrier_phases.at(sig1)) -
                (ref.rover_obs->carrier_phases.at(sig1) - ref.base_obs->carrier_phases.at(sig1));
            double obs_L2 = (sat.rover_obs->carrier_phases.at(sig2) - sat.base_obs->carrier_phases.at(sig2)) -
                (ref.rover_obs->carrier_phases.at(sig2) - ref.base_obs->carrier_phases.at(sig2));

            int idx = i - 1;

            // P1
            int r_p1 = row_offset + idx;
            L[r_p1] = obs_P1 - dd_geo;
            H[r_p1 * num_params + 0] = H_geo[0]; H[r_p1 * num_params + 1] = H_geo[1]; H[r_p1 * num_params + 2] = H_geo[2];
            double sigma_p_dd = 2.0 * std::pow(std_p, 2) * (1 / std::sin(sat.el) + 1 / std::sin(ref.el));
            R[r_p1 * num_obs + r_p1] = sigma_p_dd;

            // P2 (使用 freq2 对应的信号)
            int r_p2 = row_offset + n_dd + idx;
            L[r_p2] = obs_P2 - dd_geo;
            H[r_p2 * num_params + 0] = H_geo[0]; H[r_p2 * num_params + 1] = H_geo[1]; H[r_p2 * num_params + 2] = H_geo[2];
            R[r_p2 * num_obs + r_p2] = sigma_p_dd;

            // L1
            int r_l1 = row_offset + 2 * n_dd + idx;
            L[r_l1] = obs_L1 * lam1 - dd_geo;
            H[r_l1 * num_params + 0] = H_geo[0]; H[r_l1 * num_params + 1] = H_geo[1]; H[r_l1 * num_params + 2] = H_geo[2];
            H[r_l1 * num_params + amb_offset + idx] = lam1;
            double sigma_l_dd = 2.0 * std::pow(std_l, 2) * (1 / std::sin(sat.el) + 1 / std::sin(ref.el));
            R[r_l1 * num_obs + r_l1] = sigma_l_dd;

            // L2 (使用 freq2)
            int r_l2 = row_offset + 3 * n_dd + idx;
            L[r_l2] = obs_L2 * lam2 - dd_geo;
            H[r_l2 * num_params + 0] = H_geo[0]; H[r_l2 * num_params + 1] = H_geo[1]; H[r_l2 * num_params + 2] = H_geo[2];
            H[r_l2 * num_params + amb_offset + n_dd + idx] = lam2;
            R[r_l2 * num_obs + r_l2] = sigma_l_dd;
        }
        row_offset += 4 * n_dd;
        amb_offset += 2 * n_dd;
        };

    // --- 执行构建 ---
    if (use_gps)  build_system_dd(gps_active, n_gps_dd, SignalType::GPS_L1);
    if (use_bds2) build_system_dd(bds2_active, n_bds2_dd, SignalType::BDS_B1);
    if (use_bds3) build_system_dd(bds3_active, n_bds3_dd, SignalType::BDS_B1);

    return true;
}

/**
 * @brief 最小二乘参数估计 (调用外部矩阵函数)
 */
bool RtkSolver::estimateParametersLSQ(const std::vector<double>& L,
    const std::vector<double>& H,
    const std::vector<double>& R,
    std::vector<double>& x_hat,
    std::vector<double>& N_inv)
{
    int n_obs = L.size();
    int n_params = H.size() / n_obs;
    if (n_obs == 0 || n_params == 0) return false;

    // LSQ: x = (Hᵀ W H)⁻¹ Hᵀ W L, W = R⁻¹

    // 简化：使用对角线权重矩阵 W = diag(1/R_ii)
    std::vector<double> W(n_obs);
    for (int i = 0; i < n_obs; ++i) {
        if (R[i * n_obs + i] < 1e-9) return false;
        W[i] = 1.0 / R[i * n_obs + i];
    }

    // Hᵀ W (n_params x n_obs)
    std::vector<double> HTW(n_params * n_obs);
    for (int i = 0; i < n_params; ++i) { // 参数
        for (int j = 0; j < n_obs; ++j) { // 观测值
            // H[j * n_params + i] 是 H 的 (j, i) 元素 (C-style 存储)
            HTW[i * n_obs + j] = H[j * n_params + i] * W[j];
        }
    }

    // N = Hᵀ W H (n_params x n_params)
    std::vector<double> N(n_params * n_params, 0.0);
    std::vector<double> HT(n_params * n_obs);
    matrix_transpose(n_obs, n_params, H.data(), HT.data()); // H (n_obs x n_params) -> HT (n_params x n_obs)

    for (int i = 0; i < n_params; ++i) { // rows of N
        for (int j = 0; j < n_params; ++j) { // cols of N
            double sum = 0.0;
            for (int k = 0; k < n_obs; ++k) {
                // N[i, j] = (HT[i, k] * W[k]) * H[k, j]
                // HT[i, k] is the (i, k) element of H transpose, which is H[k, i]
                sum += HT[i * n_obs + k] * W[k] * H[k * n_params + j];
            }
            N[i * n_params + j] = sum;
        }
    }

    // N_inv = (Hᵀ W H)⁻¹
    N_inv.assign(n_params * n_params, 0.0);
    if (matrix_inv(n_params, N.data(), N_inv.data()) != 0) return false;

    // U = Hᵀ W L (n_params x 1)
    std::vector<double> U(n_params, 0.0);
    for (int i = 0; i < n_params; ++i) { // rows of U
        double sum = 0.0;
        for (int k = 0; k < n_obs; ++k) {
            // U[i] = (HT[i, k] * W[k]) * L[k]
            sum += HT[i * n_obs + k] * W[k] * L[k];
        }
        U[i] = sum;
    }

    // x_hat = N_inv * U
    x_hat.assign(n_params, 0.0);
    matrix_multiply(n_params, n_params, 1, N_inv.data(), U.data(), x_hat.data());

    return true;
}

/**
 * @brief [实现] 模糊度固定（LAMBDA算法）
 * @param float_amb 浮点模糊度
 * @param P_amb 浮点模糊度协方差矩阵 (num_amb x num_amb)
 * @param fixed_amb 输出固定整数解 (最佳解)
 * @return true 固定成功且通过 Ratio 检验
 */
 // 替换 RtkSolver::resolveAmbiguities 函数

bool RtkSolver::resolveAmbiguities(const std::vector<double>& float_amb,
    const std::vector<double>& P_amb,
    std::vector<double>& fixed_amb)
{
    int num_amb = float_amb.size();
    if (num_amb == 0) return false;

    // --- [DEBUG] 打印输入浮点解 ---
  //  std::cout << "\n[LAMBDA Input] Num Amb: " << num_amb << std::endl;
  //  mat_print(float_amb.data(), num_amb, 1, "Float Ambiguities");
    // mat_print(P_amb.data(), num_amb, num_amb, "Covariance Matrix");

    // 1. 强制协方差矩阵对称化
    std::vector<double> P_amb_copy = P_amb;
    for (int i = 0; i < num_amb; ++i) {
        for (int j = i + 1; j < num_amb; ++j) {
            double val = (P_amb_copy[i * num_amb + j] + P_amb_copy[j * num_amb + i]) * 0.5;
            P_amb_copy[i * num_amb + j] = val;
            P_amb_copy[j * num_amb + i] = val;
        }
    }

    // 2. LAMBDA 搜索
    bool lambda_success = false;
    int m = 2; // 候选解数量
    std::vector<double> F(num_amb * m);
    std::vector<double> s(m);

    // 尝试不同的正则化步长，以防矩阵病态
    std::vector<double> reg_steps = { 0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2 };
    // 注意：我添加了 0.0 作为第一步，先尝试无正则化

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
            // 如果需要正则化才能成功，最好打印个警告
            if (reg > 0.0) std::cout << "[LAMBDA Warning] Succeeded with regularization: " << reg << std::endl;
            break;
        }
    }

    if (!lambda_success) {
        std::cout << "[LAMBDA Fail] Search failed even after regularization." << std::endl;
        last_ratio_ = 0.0;
        return false;
    }

    // 3. Ratio 检验
    double ratio = 0.0;
    if (s[0] > 1e-15) {
        ratio = s[1] / s[0];
    }
    last_ratio_ = ratio;

    // --- [DEBUG] 打印 Ratio 结果 ---
    std::cout << "[LAMBDA Ratio] Best Dist(s[0]): " << s[0]
        << ", 2nd Dist(s[1]): " << s[1]
        << " | Ratio: " << ratio
        << " / Thresh: " << options_.ratio_threshold << std::endl;

    if (ratio > options_.ratio_threshold) {
        fixed_amb.assign(F.begin(), F.begin() + num_amb); // 最佳固定解

        // 打印固定后的整数解
        std::cout << " -> FIXED Integers: ";
        for (double v : fixed_amb) std::cout << (long long)std::round(v) << " ";
        std::cout << std::endl;

        return true;
    }

    std::cout << " -> Ratio Test FAILED." << std::endl;
    return false;
}
/**
 * @brief [新增] 模糊度固定后修正坐标的私有辅助函数
 * @param N_inv LSQ协方差矩阵 P (num_params x num_params)
 * @param float_amb 浮点模糊度
 * @param fixed_amb 固定整数模糊度
 * @param solution 待修正的定位解
 * @return true 修正成功, false 失败
 */
bool RtkSolver::applyFixedSolution(const std::vector<double>& N_inv,
    const std::vector<double>& float_amb,
    const std::vector<double>& fixed_amb,
    PositionSolution& solution)
{
    int num_params = float_states_.size();
    int num_amb = float_amb.size();

    if (num_amb == 0 || N_inv.empty()) return false;

    // 1. 提取 Q_ba (位置-模糊度协方差子矩阵, 3 x num_amb)
    std::vector<double> Q_ba(3 * num_amb);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < num_amb; ++j) {
            // N_inv 索引: P[i, 3+j]
            Q_ba[i * num_amb + j] = N_inv[i * num_params + (3 + j)];
        }
    }

    // 2. 提取 P_amb (模糊度协方差子矩阵, num_amb x num_amb)
    std::vector<double> P_amb(num_amb * num_amb);
    for (int i = 0; i < num_amb; ++i) {
        for (int j = 0; j < num_amb; ++j) {
            // N_inv 索引: P[3+i, 3+j]
            P_amb[i * num_amb + j] = N_inv[(3 + i) * num_params + (3 + j)];
        }
    }

    // 3. 计算 P_amb 逆矩阵
    std::vector<double> P_amb_inv(num_amb * num_amb);
    if (matrix_inv(num_amb, P_amb.data(), P_amb_inv.data()) != 0) {
        std::cerr << "[RTK ERROR] Failed to invert P_amb for coordinate update." << std::endl;
        return false;
    }

    // 4. 计算 delta_amb = a_float - a_fix
    std::vector<double> amb_diff(num_amb);
    for (int i = 0; i < num_amb; ++i) amb_diff[i] = float_amb[i] - fixed_amb[i];

    // 5. 计算坐标修正: dx = -Q_ba * P_amb_inv * delta_amb

    // tmp = P_amb_inv * amb_diff (num_amb x 1)
    std::vector<double> tmp(num_amb, 0.0);
    // matrix_multiply(m, n, p, a, b, c) -> c(m x p) = a(m x n) * b(n x p)
    matrix_multiply(num_amb, num_amb, 1, P_amb_inv.data(), amb_diff.data(), tmp.data());

    // correction = Q_ba * tmp (3 x 1)
    std::vector<double> correction(3, 0.0);
    matrix_multiply(3, num_amb, 1, Q_ba.data(), tmp.data(), correction.data());

    // 6. 更新位置
    solution.x -= correction[0];
    solution.y -= correction[1];
    solution.z -= correction[2];

    return true;
}
/**
 * @brief RTK处理单历元主函数
 */
RTKStatus RtkSolver::processEpoch(const EpochObservation& rover_obs,
    const EpochObservation& base_obs,
    const std::map<int, Ephemeris>& gps_eph,
    const std::map<int, Ephemeris>& bds_eph,
    const double* base_xyz,
    PositionSolution& solution)
{
    // 1. 初始坐标设为 SPP 结果
    double rover_approx_xyz[3] = { solution.x, solution.y, solution.z };

    // 2. 选择所有共视卫星并进行周跳检测
    auto common_sats = selectCommonSatellites(rover_obs, base_obs, gps_eph, bds_eph, rover_approx_xyz);
    detectCycleSlips(common_sats);

    int total_sats = common_sats.size();
    if (total_sats < 5) return RTKStatus::NONE;

    // 3. 构建双差观测方程
    std::vector<double> L, H, R;
    if (!buildDoubleDifferenceEquations(common_sats, rover_approx_xyz, base_xyz, L, H, R)) {
        return RTKStatus::NONE;
    }

    int num_params = H.size() / L.size();
    int num_obs = L.size();
    int num_amb = num_params - 3; // X, Y, Z 是前三个参数

    // 4. 浮点解 (Least Squares)
    std::vector<double> x_hat, N_inv;
    if (!estimateParametersLSQ(L, H, R, x_hat, N_inv)) return RTKStatus::FLOAT;

    // 5. 纠正位置近似值 (浮点解结果)
    solution.x += x_hat[0];
    solution.y += x_hat[1];
    solution.z += x_hat[2];
    solution.num_sats = total_sats;

    // 6. 提取浮点模糊度及其协方差 (存储在成员变量中，以便 applyFixedSolution 使用)
    float_states_ = x_hat;
    state_covariance_ = N_inv;

    if (num_amb == 0) {
        last_ratio_ = 0.0;
        return RTKStatus::FLOAT;
    }

    std::vector<double> float_amb(num_amb);
    std::vector<double> P_amb(num_amb * num_amb);
    for (int i = 0; i < num_amb; ++i) float_amb[i] = x_hat[3 + i];
    for (int i = 0; i < num_amb; ++i) {
        for (int j = 0; j < num_amb; ++j) {
            P_amb[i * num_amb + j] = N_inv[(3 + i) * num_params + (3 + j)];
        }
    }

    // 7. 模糊度固定 (LAMBDA)
    std::vector<double> fixed_amb;
    if (resolveAmbiguities(float_amb, P_amb, fixed_amb)) {

        // 8. 应用固定解修正坐标
        if (applyFixedSolution(N_inv, float_amb, fixed_amb, solution)) {
            // std::cout << "[RTK] >> FIX SUCCESS <<" << std::endl; 
            return RTKStatus::FIX;
        }
    }

    // std::cout << "[RTK] >> FLOAT SOLUTION <<" << std::endl; 
    return RTKStatus::FLOAT;
}

/**
 * @brief RTK处理函数（全局接口）
 */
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