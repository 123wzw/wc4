#include <cmath>
#include <complex>
#include <vector>
#include <cstdlib>
#include <cstring>
#include <algorithm>

using namespace std;

typedef complex<double> cdouble;

static const double EPS_KX  = 1e-14;
static const double SINC_THRESH = 0.05;

static inline cdouble sinc_series(const cdouble& z) {
    cdouble z2 = z * z;
    cdouble sum(1.0, 0.0);
    cdouble term(1.0, 0.0);
    for (int k = 1; k <= 12; ++k) {
        term = term * z2 / cdouble(-(double)(2*k) * (double)(2*k + 1), 0.0);
        sum  = sum + term;
        if (abs(term) < 1e-18) break;
    }
    return sum;
}

static inline cdouble safe_sin_over_z(const cdouble& z) {
    double az = abs(z);
    if (az < SINC_THRESH) {
        return sinc_series(z);
    }
    return sin(z) / z;
}

static inline cdouble safe_z_times_sin(const cdouble& z) {
    double az = abs(z);
    if (az < SINC_THRESH) {
        return z * sinc_series(z) * z;
    }
    return z * sin(z);
}

static inline cdouble safe_kx(const cdouble& kz2_raw) {
    double re = kz2_raw.real();
    double im = kz2_raw.imag();

    if (fabs(im) < 1e-18 && re <= 0.0) {
        double alpha = sqrt(-re + EPS_KX);
        return cdouble(0.0, alpha);
    }

    if (fabs(im) < 1e-18 && re > 0.0) {
        return cdouble(sqrt(re + EPS_KX), 0.0);
    }

    cdouble s = sqrt(kz2_raw);
    if (s.real() < 0.0) s = -s;
    if (fabs(s.real()) < 1e-14 && s.imag() < 0.0) s = -s;
    return s;
}

extern "C" {

struct Mat2 {
    cdouble m11, m12, m21, m22;
};

static inline Mat2 mat2_mul(const Mat2& A, const Mat2& B) {
    Mat2 R;
    R.m11 = A.m11 * B.m11 + A.m12 * B.m21;
    R.m12 = A.m11 * B.m12 + A.m12 * B.m22;
    R.m21 = A.m21 * B.m11 + A.m22 * B.m21;
    R.m22 = A.m21 * B.m12 + A.m22 * B.m22;
    return R;
}

static inline cdouble mat2_det(const Mat2& M) {
    return M.m11 * M.m22 - M.m12 * M.m21;
}

static cdouble compute_tm_matrix(const vector<cdouble>& n_list,
                                  const vector<double>& d_list,
                                  double k0, double beta,
                                  vector<cdouble>& kx_list) {
    int N = n_list.size();
    kx_list.assign(N, cdouble(0.0, 0.0));

    for (int i = 0; i < N; ++i) {
        cdouble kz2 = n_list[i] * n_list[i] * (k0 * k0) - cdouble(beta * beta, 0.0);
        kx_list[i] = safe_kx(kz2);
    }

    Mat2 M = { cdouble(1.0,0), cdouble(0.0,0), cdouble(0.0,0), cdouble(1.0,0) };

    for (int i = 1; i < N - 1; ++i) {
        cdouble kx_i   = kx_list[i];
        cdouble kx_ip1 = kx_list[i + 1];
        cdouble ni     = n_list[i];
        cdouble nip1   = n_list[i + 1];
        double d       = d_list[i - 1];

        cdouble phi = kx_i * d;
        cdouble cos_phi = cos(phi);
        cdouble sinc_phi = safe_sin_over_z(phi);
        cdouble i_sin_over_kx = cdouble(0.0, 1.0) * d * sinc_phi;
        cdouble i_kx_sin = cdouble(0.0, 1.0) * ni * ni * safe_z_times_sin(phi);

        cdouble ni2   = ni   * ni;
        cdouble nip12 = nip1 * nip1;
        cdouble ni2_inv = cdouble(1.0, 0.0) / ni2;

        cdouble D_den = cdouble(2.0, 0.0) * kx_i * nip12 + cdouble(EPS_KX, 0.0);
        cdouble D11 = (kx_i * nip12 + kx_ip1 * ni2) / D_den;
        cdouble D12 = (kx_i * nip12 - kx_ip1 * ni2) / D_den;

        Mat2 D = { D11, D12, D12, D11 };

        cdouble P12 = ni2 * i_sin_over_kx;
        cdouble P21 = i_kx_sin * ni2_inv;
        Mat2 P = { cos_phi, P12, P21, cos_phi };

        M = mat2_mul(M, mat2_mul(D, P));
    }

    return mat2_det(M);
}

static cdouble compute_te_matrix(const vector<cdouble>& n_list,
                                  const vector<double>& d_list,
                                  double k0, double beta,
                                  vector<cdouble>& kx_list) {
    int N = n_list.size();
    kx_list.assign(N, cdouble(0.0, 0.0));

    for (int i = 0; i < N; ++i) {
        cdouble kz2 = n_list[i] * n_list[i] * (k0 * k0) - cdouble(beta * beta, 0.0);
        kx_list[i] = safe_kx(kz2);
    }

    Mat2 M = { cdouble(1.0,0), cdouble(0.0,0), cdouble(0.0,0), cdouble(1.0,0) };

    for (int i = 1; i < N - 1; ++i) {
        cdouble kx_i   = kx_list[i];
        cdouble kx_ip1 = kx_list[i + 1];
        double d       = d_list[i - 1];

        cdouble phi = kx_i * d;
        cdouble cos_phi = cos(phi);
        cdouble sinc_phi = safe_sin_over_z(phi);
        cdouble i_sin_over_kx = cdouble(0.0, 1.0) * d * sinc_phi;
        cdouble i_kx_sin = cdouble(0.0, 1.0) * safe_z_times_sin(phi);

        cdouble two_kx_i = cdouble(2.0, 0.0) * kx_i + cdouble(EPS_KX, 0.0);
        cdouble D11 = (kx_i + kx_ip1) / two_kx_i;
        cdouble D12 = (kx_i - kx_ip1) / two_kx_i;

        Mat2 D = { D11, D12, D12, D11 };
        Mat2 P = { cos_phi, i_sin_over_kx, i_kx_sin, cos_phi };

        M = mat2_mul(M, mat2_mul(D, P));
    }

    return mat2_det(M);
}

static cdouble compute_det_at(const vector<cdouble>& n_list,
                              const vector<double>& d_list,
                              double k0, double beta,
                              int polarization,
                              vector<cdouble>& kx_scratch) {
    if (polarization == 0) {
        return compute_te_matrix(n_list, d_list, k0, beta, kx_scratch);
    } else {
        return compute_tm_matrix(n_list, d_list, k0, beta, kx_scratch);
    }
}

struct ModeInfo {
    vector<double> modes;
    vector<double> fvals;
};

static ModeInfo scan_modes(const vector<cdouble>& n_list,
                            const vector<double>& d_list,
                            double k0, int polarization,
                            double n_clad, double n_core,
                            int num_scans = 1200) {
    ModeInfo info;
    vector<cdouble> kx_scratch;
    kx_scratch.reserve(n_list.size());

    struct Candidate { double a, b, fa, fb, min_amp; };
    vector<Candidate> candidates;
    candidates.reserve(64);

    int window = 3;
    vector<double> buf_neff(window);
    vector<double> buf_f(window);
    int buf_ptr = 0;

    double range = n_core - n_clad - 2e-6;
    if (range <= 0.0) range = 1e-6;

    double ref_scale = 0.0;
    vector<double> scale_samples;
    scale_samples.reserve(num_scans / 25 + 4);

    int N = (int)n_list.size();
    double d_core_total = 0.0;
    for (int i = 1; i < N - 1; ++i) d_core_total += d_list[i - 1];
    double V_num = k0 * max(d_core_total, 1e-12) * sqrt(max(0.0, n_core * n_core - n_clad * n_clad));
    int max_modes_est = max(1, min(50, (int)floor(2.0 * V_num / M_PI) + 1));

    for (int s = 0; s <= num_scans; ++s) {
        double neff = n_clad + 1e-6 + range * (double)s / (double)num_scans;
        double beta = neff * k0;

        cdouble det = compute_det_at(n_list, d_list, k0, beta, polarization, kx_scratch);
        double f = det.real();

        if (!isfinite(f)) f = 1e25 * copysign(1.0, f);
        f = max(-1e20, min(1e20, f));

        if (s % 25 == 0) scale_samples.push_back(fabs(f) + 1e-30);
        ref_scale = max(ref_scale, fabs(f));

        int prev_idx = (buf_ptr - 1 + window) % window;
        if (s >= 1) {
            double f_prev = buf_f[prev_idx];
            double neff_prev = buf_neff[prev_idx];

            double both_significant = min(fabs(f_prev), fabs(f));
            double either_large = max(fabs(f_prev), fabs(f));
            bool has_sign_change = (f_prev * f < 0.0);
            bool meaningful = (both_significant > 1e-18 * ref_scale && either_large > 1e-12 * ref_scale)
                              || (either_large > 1e-8);

            if (has_sign_change && meaningful) {
                candidates.push_back({ neff_prev, neff, f_prev, f, both_significant });
            }
        }

        buf_neff[buf_ptr] = neff;
        buf_f[buf_ptr] = f;
        buf_ptr = (buf_ptr + 1) % window;
    }

    sort(scale_samples.begin(), scale_samples.end());
    double med_scale = scale_samples.empty() ? 1e-10 : scale_samples[scale_samples.size() / 2];
    ref_scale = max({ ref_scale * 1e-12, med_scale * 1e-6, 1e-14 });

    struct Refined { double neff; double det_mag; };
    vector<Refined> refined;
    refined.reserve(candidates.size());

    for (const auto& c : candidates) {
        double a = c.a, b = c.b;
        double fa = c.fa;
        double root = 0.5 * (a + b);
        double root_fmag = 1e30;

        for (int iter = 0; iter < 100; ++iter) {
            double mid = 0.5 * (a + b);
            double beta_mid = mid * k0;
            cdouble det_mid = compute_det_at(n_list, d_list, k0, beta_mid, polarization, kx_scratch);
            double fm = det_mid.real();
            if (!isfinite(fm)) fm = 1e20 * copysign(1.0, fm);

            if (fabs(b - a) < 1e-13) { root = mid; root_fmag = fabs(fm); break; }
            if (fabs(fm) < root_fmag) { root_fmag = fabs(fm); root = mid; }

            if (fa * fm < 0.0) b = mid;
            else                { a = mid; fa = fm; }
        }

        double beta_final = root * k0;
        cdouble det_final = compute_det_at(n_list, d_list, k0, beta_final, polarization, kx_scratch);
        double det_mag = fabs(det_final.real());

        double threshold = max(1e-6, ref_scale * 1000.0);
        if (det_mag < threshold) {
            bool is_dup = false;
            for (auto& r : refined) {
                if (fabs(r.neff - root) < 1e-5) {
                    is_dup = true;
                    if (det_mag < r.det_mag) {
                        r.neff = root;
                        r.det_mag = det_mag;
                    }
                    break;
                }
            }
            if (!is_dup) refined.push_back({ root, det_mag });
        }
    }

    sort(refined.begin(), refined.end(),
         [](const Refined& x, const Refined& y) { return x.neff > y.neff; });
    double threshold = max(1e-3, ref_scale * 10.0);

    info.modes.clear();
    info.fvals.clear();
    int max_physical = max(1, min(max_modes_est, 15));
    for (const auto& r : refined) {
        if ((int)info.modes.size() >= max_physical) break;
        if (r.det_mag < threshold) {
            info.modes.push_back(r.neff);
            info.fvals.push_back(r.det_mag);
        }
    }
    return info;
}

static double find_effective_index(const vector<cdouble>& n_list,
                                   const vector<double>& d_list,
                                   double k0, int polarization,
                                   double n_clad, double n_core,
                                   int mode_index) {
    ModeInfo info = scan_modes(n_list, d_list, k0, polarization, n_clad, n_core, 2000);
    if (info.modes.empty()) {
        int max_iter = 300;
        double tol = 1e-12;
        double low = n_clad + 1e-7;
        double high = n_core - 1e-7;
        vector<cdouble> kx_scratch;

        double f_low = compute_det_at(n_list, d_list, k0, low * k0, polarization, kx_scratch).real();

        for (int iter = 0; iter < max_iter; ++iter) {
            double mid = 0.5 * (low + high);
            double beta = mid * k0;
            double f_mid = compute_det_at(n_list, d_list, k0, beta, polarization, kx_scratch).real();

            if (fabs(high - low) < tol) return mid;
            if (fabs(f_mid) < 1e-14) return mid;

            if (f_low * f_mid < 0.0) high = mid;
            else                    { low = mid; f_low = f_mid; }
        }
        return 0.5 * (low + high);
    }
    int idx = min(mode_index, (int)info.modes.size() - 1);
    return info.modes[idx];
}

static void compute_field_profile(const vector<cdouble>& n_list,
                                   const vector<double>& d_list,
                                   double k0, double beta,
                                   int polarization,
                                   const vector<double>& x_grid,
                                   vector<double>& intensity_out,
                                   vector<double>& ereal_out,
                                   double& core_start,
                                   double& core_end) {
    int N = n_list.size();
    int num_pts = x_grid.size();
    intensity_out.assign(num_pts, 0.0);
    ereal_out.assign(num_pts, 0.0);

    vector<cdouble> kx_list(N);
    for (int i = 0; i < N; ++i) {
        cdouble kz2 = n_list[i] * n_list[i] * (k0 * k0) - cdouble(beta * beta, 0.0);
        kx_list[i] = safe_kx(kz2);
    }

    vector<double> x_interface(N);
    x_interface[0] = -1e300;
    double cum = 0.0;
    for (int i = 1; i < N - 1; ++i) {
        x_interface[i] = cum;
        cum += d_list[i - 1];
    }
    x_interface[N - 1] = cum;
    core_start = 0.0;
    core_end = cum;

    vector<double> kx_abs(N);
    for (int i = 0; i < N; ++i) {
        if (fabs(kx_list[i].imag()) > fabs(kx_list[i].real())) {
            kx_abs[i] = kx_list[i].imag();
        } else {
            kx_abs[i] = max(fabs(kx_list[i].real()), 1e-15);
        }
    }

    auto layer_of = [&](double x) -> int {
        for (int i = 1; i < N - 1; ++i) {
            if (x < x_interface[i + 1]) return i;
        }
        return N - 1;
    };

    auto prop_state = [](double kxa, double dist, double a_in, double b_in,
                         double& a_out, double& b_out) {
        double ph = kxa * dist;
        double c = cos(ph);
        double s = sin(ph);
        a_out = c * a_in + s * b_in / max(kxa, 1e-15);
        b_out = -kxa * s * a_in + c * b_in;
    };

    auto decay_state = [](double alpha, double dist, double a_in, double b_in,
                          double& a_out, double& b_out, bool from_left) {
        double e = exp(-alpha * fabs(dist));
        if (from_left) { a_out = a_in * e; b_out = 0.0; }
        else           { a_out = 0.0; b_out = b_in * e; }
    };

    auto cross_interface = [&](int from_layer, int to_layer,
                               double a_in, double b_in,
                               double& a_out, double& b_out) {
        double kx_a = kx_abs[from_layer];
        double kx_b = kx_abs[to_layer];
        double n_a = n_list[from_layer].real();
        double n_b = n_list[to_layer].real();

        double D11, D12;
        if (polarization == 0) {
            double inv_d = 1.0 / (2.0 * kx_a + 1e-30);
            D11 = (kx_a + kx_b) * inv_d;
            D12 = (kx_a - kx_b) * inv_d;
        } else {
            double na2 = n_a * n_a;
            double nb2 = n_b * n_b;
            double inv_d = 1.0 / (2.0 * kx_a * nb2 + 1e-30);
            D11 = (kx_a * nb2 + kx_b * na2) * inv_d;
            D12 = (kx_a * nb2 - kx_b * na2) * inv_d;
        }
        a_out = D11 * a_in + D12 * b_in;
        b_out = D12 * a_in + D11 * b_in;
    };

    auto field_at = [&](double x) -> double {
        int layer = x <= 0.0 ? 0 : layer_of(x);
        double A0 = 0.0, B0 = 1.0;
        int cur_layer = 0;
        double cur_x = x_interface[1] - 1e-15;

        double dist;
        if (x <= 0.0) {
            double alpha = kx_abs[0];
            double d_to_edge = x_interface[1] - x;
            double amp = exp(-alpha * d_to_edge);
            return amp;
        }

        double cur_A = A0;
        double cur_B = B0;

        while (cur_layer < layer) {
            int pass_layer = cur_layer + 1;
            if (pass_layer < N - 1) {
                double enter_x = x_interface[pass_layer];
                double exit_x = x_interface[pass_layer + 1];
                double stop_x = (pass_layer == layer) ? x : exit_x;
                double kxa = kx_abs[pass_layer];
                bool is_guide = (fabs(kx_list[pass_layer].imag()) < 1e-10 &&
                                 fabs(kx_list[pass_layer].real()) > 1e-15);

                if (cur_layer == 0) {
                    double a_new, b_new;
                    cross_interface(0, pass_layer, cur_A, cur_B, a_new, b_new);
                    cur_A = a_new; cur_B = b_new;
                }

                if (is_guide) {
                    double a_p, b_p;
                    prop_state(kxa, stop_x - enter_x, cur_A, cur_B, a_p, b_p);
                    cur_A = a_p; cur_B = b_p;
                } else {
                    double a_p = cur_A * exp(-kxa * (stop_x - enter_x));
                    double b_p = cur_B * exp( kxa * (stop_x - enter_x));
                    cur_A = a_p; cur_B = b_p;
                }

                if (pass_layer < layer && pass_layer < N - 2) {
                    double a_new, b_new;
                    cross_interface(pass_layer, pass_layer + 1, cur_A, cur_B, a_new, b_new);
                    cur_A = a_new; cur_B = b_new;
                }
            }
            cur_layer = pass_layer;
        }

        if (layer >= N - 1) {
            double alpha = kx_abs[N - 1];
            double amp = sqrt(cur_A * cur_A + cur_B * cur_B) + 1e-30;
            return (cur_A / amp) * exp(-alpha * (x - cum));
        }

        return cur_A;
    };

    int mid_idx = num_pts / 2;
    double mid_x = 0.5 * (x_grid[0] + x_grid[num_pts - 1]);
    if (0.0 <= mid_x && mid_x <= cum) mid_x = 0.5 * cum;
    double ref_val = fabs(field_at(mid_x));
    if (ref_val < 1e-30) ref_val = 1.0;

    double max_I = 0.0;
    for (int idx = 0; idx < num_pts; ++idx) {
        double E = field_at(x_grid[idx]) / ref_val;
        double I = E * E;
        ereal_out[idx] = E;
        intensity_out[idx] = I;
        if (I > max_I) max_I = I;
    }
    if (max_I > 0.0) {
        double inv_m = 1.0 / sqrt(max_I);
        for (int idx = 0; idx < num_pts; ++idx) {
            intensity_out[idx] /= max_I;
            ereal_out[idx] *= inv_m;
        }
    }
}

static thread_local vector<cdouble>  tl_n;
static thread_local vector<double>   tl_d;
static thread_local vector<double>   tl_x;
static thread_local vector<double>   tl_I;
static thread_local vector<double>   tl_E;

__attribute__((used))
double* compute_electric_field(double wavelength, int num_layers,
                                double* n_arr, double* d_arr,
                                double x_min, double x_max,
                                int num_points, double neff_guess,
                                int polarization,
                                int mode_index = 0) {
    if (num_layers < 3 || num_points < 2 || wavelength <= 0.0) {
        return nullptr;
    }

    double k0 = 2.0 * M_PI / wavelength;

    tl_n.assign(num_layers, cdouble(0.0, 0.0));
    for (int i = 0; i < num_layers; ++i) {
        tl_n[i] = cdouble(n_arr[i], 0.0);
    }

    tl_d.clear();
    tl_d.reserve(num_layers - 2);
    for (int i = 0; i < num_layers - 2; ++i) {
        tl_d.push_back(max(fabs(d_arr[i]), 1e-12));
    }

    double n_clad = max(n_arr[0], n_arr[num_layers - 1]);
    double n_core = n_arr[1];
    for (int i = 2; i < num_layers - 1; ++i) {
        if (n_arr[i] > n_core) n_core = n_arr[i];
    }

    if (n_core <= n_clad) n_core = n_clad + 0.01;

    double neff = neff_guess;
    if (neff <= n_clad + 1e-10 || neff >= n_core - 1e-10) {
        neff = find_effective_index(tl_n, tl_d, k0, polarization, n_clad, n_core, mode_index);
    }
    double beta = neff * k0;

    tl_x.assign(num_points, 0.0);
    double dx = (x_max - x_min) / (double)(num_points - 1);
    for (int i = 0; i < num_points; ++i) {
        tl_x[i] = x_min + (double)i * dx;
    }

    double cs, ce;
    compute_field_profile(tl_n, tl_d, k0, beta, polarization, tl_x, tl_I, tl_E, cs, ce);

    size_t total_sz = sizeof(double) * (size_t)(num_points * 2 + 2);
    double* result = (double*)malloc(total_sz);
    if (!result) return nullptr;

    result[0] = neff;
    result[1] = beta;
    memcpy(result + 2, tl_I.data(), sizeof(double) * num_points);
    memcpy(result + 2 + num_points, tl_E.data(), sizeof(double) * num_points);

    return result;
}

__attribute__((used))
void free_result(double* ptr) {
    if (ptr) {
        free(ptr);
        ptr = nullptr;
    }
}

__attribute__((used))
int get_num_modes(double wavelength, int num_layers,
                   double* n_arr, double* d_arr,
                   int polarization) {
    if (num_layers < 3 || wavelength <= 0.0) return 0;

    double k0 = 2.0 * M_PI / wavelength;

    tl_n.assign(num_layers, cdouble(0.0, 0.0));
    for (int i = 0; i < num_layers; ++i) {
        tl_n[i] = cdouble(n_arr[i], 0.0);
    }

    tl_d.clear();
    tl_d.reserve(num_layers - 2);
    for (int i = 0; i < num_layers - 2; ++i) {
        tl_d.push_back(max(fabs(d_arr[i]), 1e-12));
    }

    double n_clad = max(n_arr[0], n_arr[num_layers - 1]);
    double n_core = n_arr[1];
    for (int i = 2; i < num_layers - 1; ++i) {
        if (n_arr[i] > n_core) n_core = n_arr[i];
    }
    if (n_core <= n_clad) return 0;

    ModeInfo info = scan_modes(tl_n, tl_d, k0, polarization, n_clad, n_core, 2000);
    return (int)info.modes.size();
}

__attribute__((used))
void clear_heap_caches() {
    tl_n.clear();   tl_n.shrink_to_fit();
    tl_d.clear();   tl_d.shrink_to_fit();
    tl_x.clear();   tl_x.shrink_to_fit();
    tl_I.clear();   tl_I.shrink_to_fit();
    tl_E.clear();   tl_E.shrink_to_fit();
}

__attribute__((used))
double* compute_all_modes_field(double wavelength, int num_layers,
                                 double* n_arr, double* d_arr,
                                 int polarization,
                                 double x_min, double x_max,
                                 int num_points,
                                 int* out_num_modes) {
    if (num_layers < 3 || wavelength <= 0.0 || num_points < 2) {
        if (out_num_modes) *out_num_modes = 0;
        return nullptr;
    }

    double k0 = 2.0 * M_PI / wavelength;

    tl_n.assign(num_layers, cdouble(0.0, 0.0));
    for (int i = 0; i < num_layers; ++i) {
        tl_n[i] = cdouble(n_arr[i], 0.0);
    }

    tl_d.clear();
    tl_d.reserve(num_layers - 2);
    for (int i = 0; i < num_layers - 2; ++i) {
        tl_d.push_back(max(fabs(d_arr[i]), 1e-12));
    }

    double n_clad = max(n_arr[0], n_arr[num_layers - 1]);
    double n_core = n_arr[1];
    for (int i = 2; i < num_layers - 1; ++i) {
        if (n_arr[i] > n_core) n_core = n_arr[i];
    }
    if (n_core <= n_clad) n_core = n_clad + 0.01;

    ModeInfo info = scan_modes(tl_n, tl_d, k0, polarization, n_clad, n_core, 2000);
    int M = (int)info.modes.size();
    if (out_num_modes) *out_num_modes = M;

    if (M == 0) return nullptr;

    double dx = (x_max - x_min) / (double)(num_points - 1);
    tl_x.assign(num_points, 0.0);
    for (int i = 0; i < num_points; ++i) {
        tl_x[i] = x_min + (double)i * dx;
    }

    size_t total_sz = sizeof(double) * (size_t)(M * (num_points * 2 + 2));
    double* result = (double*)malloc(total_sz);
    if (!result) return nullptr;

    for (int m = 0; m < M; ++m) {
        double neff = info.modes[m];
        double beta = neff * k0;

        vector<double> I_buf, E_buf;
        double cs, ce;
        compute_field_profile(tl_n, tl_d, k0, beta, polarization, tl_x, I_buf, E_buf, cs, ce);

        double power = 0.0;
        for (int i = 0; i < num_points; ++i) power += I_buf[i];
        power *= dx;

        double* base = result + (size_t)m * (num_points * 2 + 2);
        base[0] = neff;
        base[1] = power;
        memcpy(base + 2, I_buf.data(), sizeof(double) * num_points);
        memcpy(base + 2 + num_points, E_buf.data(), sizeof(double) * num_points);
    }

    return result;
}

}
