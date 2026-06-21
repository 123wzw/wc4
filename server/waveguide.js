const EPS_KX = 1e-14;
const SINC_THRESH = 0.05;

const Complex = {
    add: (a, b) => ({ re: a.re + b.re, im: a.im + b.im }),
    sub: (a, b) => ({ re: a.re - b.re, im: a.im - b.im }),
    mul: (a, b) => ({
        re: a.re * b.re - a.im * b.im,
        im: a.re * b.im + a.im * b.re
    }),
    mulReal: (a, r) => ({ re: a.re * r, im: a.im * r }),
    div: (a, b) => {
        const d = b.re * b.re + b.im * b.im + 1e-30;
        return {
            re: (a.re * b.re + a.im * b.im) / d,
            im: (a.im * b.re - a.re * b.im) / d
        };
    },
    divReal: (a, r) => ({ re: a.re / (r + 1e-30), im: a.im / (r + 1e-30) }),
    abs: (z) => Math.sqrt(z.re * z.re + z.im * z.im),
    exp: (z) => {
        const er = Math.exp(z.re);
        return { re: er * Math.cos(z.im), im: er * Math.sin(z.im) };
    },
    cos: (z) => ({
        re: Math.cos(z.re) * Math.cosh(z.im),
        im: -Math.sin(z.re) * Math.sinh(z.im)
    }),
    sin: (z) => ({
        re: Math.sin(z.re) * Math.cosh(z.im),
        im: Math.cos(z.re) * Math.sinh(z.im)
    }),
    conj: (z) => ({ re: z.re, im: -z.im }),
    real: (r) => ({ re: r, im: 0 }),
    imag: (r) => ({ re: 0, im: r }),
    sqrt: (z) => {
        if (z.im === 0) {
            if (z.re >= 0) return { re: Math.sqrt(z.re), im: 0 };
            else return { re: 0, im: Math.sqrt(-z.re) };
        }
        const r = Math.sqrt(z.re * z.re + z.im * z.im);
        const re = Math.sqrt((r + z.re) / 2.0);
        let im = Math.sqrt((r - z.re) / 2.0);
        if (z.im < 0) im = -im;
        return { re, im };
    }
};

function sinc_series(z) {
    const z2 = {
        re: z.re * z.re - z.im * z.im,
        im: 2 * z.re * z.im
    };
    let sum = { re: 1.0, im: 0.0 };
    let term = { re: 1.0, im: 0.0 };
    for (let k = 1; k <= 12; k++) {
        const denom = -(2 * k) * (2 * k + 1);
        term = {
            re: (term.re * z2.re - term.im * z2.im) / denom,
            im: (term.re * z2.im + term.im * z2.re) / denom
        };
        sum = {
            re: sum.re + term.re,
            im: sum.im + term.im
        };
        if (Math.sqrt(term.re * term.re + term.im * term.im) < 1e-18) break;
    }
    return sum;
}

function safe_sin_over_z(z) {
    const az = Complex.abs(z);
    if (az < SINC_THRESH) {
        return sinc_series(z);
    }
    return Complex.div(Complex.sin(z), z);
}

function safe_z_times_sin(z) {
    const az = Complex.abs(z);
    if (az < SINC_THRESH) {
        const s = sinc_series(z);
        return Complex.mul(Complex.mul(z, s), z);
    }
    return Complex.mul(z, Complex.sin(z));
}

function safe_kx(kz2) {
    const re = kz2.re;
    const im = kz2.im;

    if (Math.abs(im) < 1e-18 && re <= 0.0) {
        const alpha = Math.sqrt(-re + EPS_KX);
        return { re: 0.0, im: alpha };
    }

    if (Math.abs(im) < 1e-18 && re > 0.0) {
        return { re: Math.sqrt(re + EPS_KX), im: 0.0 };
    }

    let s = Complex.sqrt(kz2);
    if (s.re < 0.0) s = { re: -s.re, im: -s.im };
    if (Math.abs(s.re) < 1e-14 && s.im < 0.0) s = { re: -s.re, im: -s.im };
    return s;
}

function computeKxList(nList, k0, beta) {
    const beta_sq = beta * beta;
    const k0_sq = k0 * k0;
    return nList.map(n => {
        const n_sq_re = n.re * n.re - n.im * n.im;
        const n_sq_im = 2 * n.re * n.im;
        const kz2 = {
            re: n_sq_re * k0_sq - beta_sq,
            im: n_sq_im * k0_sq
        };
        return safe_kx(kz2);
    });
}

function mat2Mul(A, B) {
    const a11b11 = Complex.mul(A.m11, B.m11);
    const a12b21 = Complex.mul(A.m12, B.m21);
    const a11b12 = Complex.mul(A.m11, B.m12);
    const a12b22 = Complex.mul(A.m12, B.m22);
    const a21b11 = Complex.mul(A.m21, B.m11);
    const a22b21 = Complex.mul(A.m22, B.m21);
    const a21b12 = Complex.mul(A.m21, B.m12);
    const a22b22 = Complex.mul(A.m22, B.m22);
    return {
        m11: Complex.add(a11b11, a12b21),
        m12: Complex.add(a11b12, a12b22),
        m21: Complex.add(a21b11, a22b21),
        m22: Complex.add(a21b12, a22b22)
    };
}

function mat2Det(M) {
    return Complex.sub(Complex.mul(M.m11, M.m22), Complex.mul(M.m12, M.m21));
}

function computeTEMatrix(nList, dList, k0, beta, polarization) {
    const N = nList.length;
    const kxList = computeKxList(nList, k0, beta);

    let M = {
        m11: Complex.real(1.0), m12: Complex.real(0.0),
        m21: Complex.real(0.0), m22: Complex.real(1.0)
    };

    for (let i = 1; i < N - 1; i++) {
        const kx_i = kxList[i];
        const kx_ip1 = kxList[i + 1];
        const ni = nList[i];
        const nip1 = nList[i + 1];
        const d = dList[i - 1];

        const phi = Complex.mulReal(kx_i, d);
        const cos_phi = Complex.cos(phi);
        const sinc_phi = safe_sin_over_z(phi);
        const i_sin_over_kx = { re: -d * sinc_phi.im, im: d * sinc_phi.re };

        const z_sin = safe_z_times_sin(phi);
        const i_kx_sin_base = { re: -z_sin.im, im: z_sin.re };

        let D, P;

        if (polarization === 0) {
            const two_kx_i = Complex.add(Complex.mulReal(kx_i, 2.0), Complex.real(EPS_KX));
            const D11 = Complex.div(Complex.add(kx_i, kx_ip1), two_kx_i);
            const D12 = Complex.div(Complex.sub(kx_i, kx_ip1), two_kx_i);
            D = { m11: D11, m12: D12, m21: D12, m22: D11 };
            P = {
                m11: cos_phi,
                m12: i_sin_over_kx,
                m21: i_kx_sin_base,
                m22: cos_phi
            };
        } else {
            const ni2 = { re: ni.re * ni.re - ni.im * ni.im, im: 2 * ni.re * ni.im };
            const nip12 = { re: nip1.re * nip1.re - nip1.im * nip1.im, im: 2 * nip1.re * nip1.im };
            const D_den = Complex.add(
                Complex.mul(Complex.mulReal(kx_i, 2.0), nip12),
                Complex.real(EPS_KX)
            );
            const D11 = Complex.div(
                Complex.add(Complex.mul(kx_i, nip12), Complex.mul(kx_ip1, ni2)),
                D_den
            );
            const D12 = Complex.div(
                Complex.sub(Complex.mul(kx_i, nip12), Complex.mul(kx_ip1, ni2)),
                D_den
            );
            D = { m11: D11, m12: D12, m21: D12, m22: D11 };

            const ni2_inv = Complex.div(Complex.real(1.0), ni2);
            P = {
                m11: cos_phi,
                m12: Complex.mul(ni2, i_sin_over_kx),
                m21: Complex.mul(i_kx_sin_base, ni2_inv),
                m22: cos_phi
            };
        }

        const T = mat2Mul(D, P);
        M = mat2Mul(M, T);
    }

    return { det: mat2Det(M), kxList };
}

function scanModes(nList, dList, k0, polarization, nClad, nCore, numScans = 1200) {
    const candidates = [];
    const buf_neff = new Array(3);
    const buf_f = new Array(3);
    let buf_ptr = 0;

    let range = nCore - nClad - 2e-6;
    if (range <= 0.0) range = 1e-6;

    let ref_scale = 0.0;
    const scale_samples = [];
    const N = nList.length;
    let d_core_total = 0;
    for (let i = 1; i < N - 1; i++) d_core_total += dList[i - 1];
    const V_num = k0 * Math.max(d_core_total, 1e-12) * Math.sqrt(Math.max(0, nCore * nCore - nClad * nClad));
    const max_modes_est = Math.max(1, Math.min(50, Math.floor(2 * V_num / Math.PI) + 1));

    for (let s = 0; s <= numScans; s++) {
        const neff = nClad + 1e-6 + range * (s / numScans);
        const beta = neff * k0;

        const { det } = computeTEMatrix(nList, dList, k0, beta, polarization);
        let f = det.re;

        if (!isFinite(f)) f = 1e25 * Math.sign(f || 1);
        f = Math.max(-1e20, Math.min(1e20, f));

        if (s % 25 === 0) scale_samples.push(Math.abs(f) + 1e-30);
        ref_scale = Math.max(ref_scale, Math.abs(f));

        const prev_idx = (buf_ptr - 1 + 3) % 3;
        if (s >= 1) {
            const f_prev = buf_f[prev_idx];
            const neff_prev = buf_neff[prev_idx];

            const both_significant = Math.min(Math.abs(f_prev), Math.abs(f));
            const either_large = Math.max(Math.abs(f_prev), Math.abs(f));

            const has_sign_change = (f_prev * f < 0.0);
            const meaningful_amplitude = (both_significant > 1e-18 * ref_scale && either_large > 1e-12 * ref_scale)
                                        || (either_large > 1e-8);

            if (has_sign_change && meaningful_amplitude) {
                candidates.push({ a: neff_prev, b: neff, fa: f_prev, fb: f, min_amp: both_significant });
            }
        }

        buf_neff[buf_ptr] = neff;
        buf_f[buf_ptr] = f;
        buf_ptr = (buf_ptr + 1) % 3;
    }

    scale_samples.sort((a, b) => a - b);
    const med_scale = scale_samples[Math.floor(scale_samples.length / 2)] || 1e-10;
    ref_scale = Math.max(ref_scale * 1e-12, med_scale * 1e-6, 1e-14);

    const refined = [];
    for (const c of candidates) {
        let a = c.a, b = c.b;
        let fa = c.fa;

        let root = null;
        let root_fmag = Infinity;

        for (let iter = 0; iter < 100; iter++) {
            const mid = 0.5 * (a + b);
            const beta_mid = mid * k0;
            const { det: detMid } = computeTEMatrix(nList, dList, k0, beta_mid, polarization);
            let fm = detMid.re;
            if (!isFinite(fm)) fm = 1e20 * Math.sign(fm || 1);

            if (Math.abs(b - a) < 1e-13) { root = mid; root_fmag = Math.abs(fm); break; }
            if (Math.abs(fm) < Math.abs(root_fmag)) { root_fmag = Math.abs(fm); root = mid; }

            if (fa * fm < 0.0) b = mid;
            else { a = mid; fa = fm; }
        }
        if (root === null) { root = 0.5 * (a + b); }

        const beta_final = root * k0;
        const { det: detFinal } = computeTEMatrix(nList, dList, k0, beta_final, polarization);
        const det_mag = Math.abs(detFinal.re);

        if (det_mag < Math.max(1e-6, ref_scale * 1000.0)) {
            let is_dup = false;
            for (const r of refined) {
                if (Math.abs(r.neff - root) < 1e-5) {
                    is_dup = true;
                    if (det_mag < r.det_mag) {
                        r.neff = root;
                        r.det_mag = det_mag;
                    }
                    break;
                }
            }
            if (!is_dup) refined.push({ neff: root, det_mag });
        }
    }

    const all_valid = refined.filter(x => x.det_mag < Math.max(1e-3, ref_scale * 10.0));

    all_valid.sort((x, y) => y.neff - x.neff);
    const max_physical = Math.max(1, Math.min(max_modes_est, 15));
    const best = all_valid.slice(0, max_physical);
    return best.map(x => x.neff);
}

function findEffectiveIndex(nList, dList, k0, polarization, nClad, nCore, modeIndex) {
    const modes = scanModes(nList, dList, k0, polarization, nClad, nCore, 2000);

    if (modes.length > 0) {
        const idx = Math.min(modeIndex, modes.length - 1);
        return modes[idx];
    }

    let low = nClad + 1e-7;
    let high = nCore - 1e-7;
    let f_low = computeTEMatrix(nList, dList, k0, low * k0, polarization).det.re;

    for (let iter = 0; iter < 300; iter++) {
        const mid = 0.5 * (low + high);
        const f_mid = computeTEMatrix(nList, dList, k0, mid * k0, polarization).det.re;

        if (Math.abs(high - low) < 1e-12) return mid;
        if (Math.abs(f_mid) < 1e-14) return mid;

        if (f_low * f_mid < 0.0) high = mid;
        else { low = mid; f_low = f_mid; }
    }

    return 0.5 * (low + high);
}

function computeFieldProfile(nList, dList, k0, beta, polarization, xGrid) {
    const N = nList.length;
    const numPoints = xGrid.length;
    const intensity = new Float64Array(numPoints);
    const eReal = new Float64Array(numPoints);

    const kxList = computeKxList(nList, k0, beta);

    const x_interface = new Array(N);
    x_interface[0] = -1e300;
    let cum = 0.0;
    for (let i = 1; i < N - 1; i++) {
        x_interface[i] = cum;
        cum += dList[i - 1];
    }
    x_interface[N - 1] = cum;
    const coreStart = 0.0;
    const coreEnd = cum;

    const kx_abs = new Array(N);
    for (let i = 0; i < N; i++) {
        if (Math.abs(kxList[i].im) > Math.abs(kxList[i].re)) {
            kx_abs[i] = Math.abs(kxList[i].im);
        } else {
            kx_abs[i] = Math.max(Math.abs(kxList[i].re), 1e-15);
        }
    }

    function layer_of(x) {
        for (let i = 1; i < N - 1; i++) {
            if (x < x_interface[i + 1]) return i;
        }
        return N - 1;
    }

    function cross_interface(from_layer, to_layer, a_in, b_in) {
        const kx_a = kx_abs[from_layer];
        const kx_b = kx_abs[to_layer];
        const n_a = nList[from_layer].re;
        const n_b = nList[to_layer].re;
        let D11, D12;
        if (polarization === 0) {
            const inv_d = 1.0 / (2.0 * kx_a + 1e-30);
            D11 = (kx_a + kx_b) * inv_d;
            D12 = (kx_a - kx_b) * inv_d;
        } else {
            const na2 = n_a * n_a;
            const nb2 = n_b * n_b;
            const inv_d = 1.0 / (2.0 * kx_a * nb2 + 1e-30);
            D11 = (kx_a * nb2 + kx_b * na2) * inv_d;
            D12 = (kx_a * nb2 - kx_b * na2) * inv_d;
        }
        return [D11 * a_in + D12 * b_in, D12 * a_in + D11 * b_in];
    }

    function prop_guide(kxa, dist, a_in, b_in) {
        const ph = kxa * dist;
        const c = Math.cos(ph);
        const s = Math.sin(ph);
        return [
            c * a_in + s * b_in / Math.max(kxa, 1e-15),
            -kxa * s * a_in + c * b_in
        ];
    }

    function field_at(x) {
        if (x <= 0.0) {
            const alpha = kx_abs[0];
            const d_to_edge = x_interface[1] - x;
            return Math.exp(-alpha * d_to_edge);
        }

        const target_layer = layer_of(x);
        let cur_A = 0.0;
        let cur_B = 1.0;
        let cur_layer = 0;

        while (cur_layer < target_layer) {
            const pass_layer = cur_layer + 1;

            if (pass_layer < N - 1) {
                const enter_x = x_interface[pass_layer];
                const exit_x = x_interface[pass_layer + 1];
                const stop_x = (pass_layer === target_layer) ? x : exit_x;
                const kxa = kx_abs[pass_layer];
                const kx = kxList[pass_layer];
                const is_guide = (Math.abs(kx.im) < 1e-10 && Math.abs(kx.re) > 1e-15);

                if (cur_layer === 0) {
                    const [an, bn] = cross_interface(0, pass_layer, cur_A, cur_B);
                    cur_A = an; cur_B = bn;
                }

                if (is_guide) {
                    const [an, bn] = prop_guide(kxa, stop_x - enter_x, cur_A, cur_B);
                    cur_A = an; cur_B = bn;
                } else {
                    const d = stop_x - enter_x;
                    cur_A = cur_A * Math.exp(-kxa * d);
                    cur_B = cur_B * Math.exp(kxa * d);
                }

                if (pass_layer < target_layer && pass_layer < N - 2) {
                    const [an, bn] = cross_interface(pass_layer, pass_layer + 1, cur_A, cur_B);
                    cur_A = an; cur_B = bn;
                }
            }
            cur_layer = pass_layer;
        }

        if (target_layer >= N - 1) {
            const alpha = kx_abs[N - 1];
            const amp = Math.sqrt(cur_A * cur_A + cur_B * cur_B) + 1e-30;
            return (cur_A / amp) * Math.exp(-alpha * (x - cum));
        }

        return cur_A;
    }

    const mid_x = 0.5 * (coreStart + coreEnd);
    const ref_val = Math.abs(field_at(mid_x)) || 1.0;

    let max_I = 0.0;
    for (let idx = 0; idx < numPoints; idx++) {
        const E = field_at(xGrid[idx]) / ref_val;
        const I = E * E;
        eReal[idx] = E;
        intensity[idx] = I;
        if (I > max_I) max_I = I;
    }

    if (max_I > 0.0) {
        const inv_I = 1.0 / max_I;
        const inv_E = 1.0 / Math.sqrt(max_I);
        for (let idx = 0; idx < numPoints; idx++) {
            intensity[idx] *= inv_I;
            eReal[idx] *= inv_E;
        }
    }

    return { intensity, eReal, coreStart, coreEnd };
}

function computeWaveguide(params) {
    const {
        wavelength,
        layers,
        xMin,
        xMax,
        numPoints,
        polarization = 0,
        neffGuess = 0,
        modeIndex = 0
    } = params;

    if (wavelength <= 0) throw new Error('波长必须为正数');
    if (numPoints < 2) throw new Error('采样点数必须≥2');

    const k0 = 2 * Math.PI / wavelength;
    const numLayers = layers.length;

    if (numLayers < 3) throw new Error('至少需要3层（衬底/芯层/覆盖层）');

    const nList = layers.map(l => ({ re: l.n, im: l.k || 0 }));
    const dList = [];
    for (let i = 1; i < numLayers - 1; i++) {
        const d = layers[i].d;
        dList.push(d === undefined || d === null ? 0.5 : Math.max(Math.abs(d), 1e-12));
    }

    const nValues = layers.map(l => l.n);
    const nClad = Math.max(nValues[0], nValues[numLayers - 1]);
    let nCore = nValues[1];
    for (let i = 2; i < numLayers - 1; i++) {
        if (nValues[i] > nCore) nCore = nValues[i];
    }

    if (nCore <= nClad) {
        nCore = nClad + 0.01;
    }

    let neff = neffGuess;
    let allModes = [];

    try {
        allModes = scanModes(nList, dList, k0, polarization, nClad, nCore, 2000);
    } catch (e) {
        allModes = [];
    }

    if (allModes.length > 0) {
        const idx = Math.min(modeIndex, allModes.length - 1);
        neff = allModes[idx];
    } else if (neff <= nClad + 1e-10 || neff >= nCore - 1e-10) {
        try {
            neff = findEffectiveIndex(nList, dList, k0, polarization, nClad, nCore, modeIndex);
        } catch (e) {
            neff = (nClad + nCore) / 2.0;
        }
    }

    const beta = neff * k0;

    const dx = (xMax - xMin) / (numPoints - 1);
    const xGrid = new Float64Array(numPoints);
    for (let i = 0; i < numPoints; i++) {
        xGrid[i] = xMin + i * dx;
    }

    const { intensity, eReal, coreStart, coreEnd } = computeFieldProfile(
        nList, dList, k0, beta, polarization, xGrid
    );

    const layerBoundaries = [];
    let lb_cum = 0;
    layerBoundaries.push({ x: null, n: layers[0].n, name: layers[0].name || '衬底' });
    for (let i = 1; i < numLayers - 1; i++) {
        layerBoundaries.push({
            x: lb_cum,
            d: dList[i - 1],
            n: layers[i].n,
            name: layers[i].name || `层${i}`
        });
        lb_cum += dList[i - 1];
    }
    layerBoundaries.push({ x: null, n: layers[numLayers - 1].n, name: layers[numLayers - 1].name || '覆盖层' });

    return {
        neff,
        beta,
        nClad,
        nCore,
        modesFound: allModes,
        polarization: polarization === 0 ? 'TE' : 'TM',
        wavelength,
        k0,
        xMin,
        xMax,
        numPoints,
        dx,
        intensity: Array.from(intensity),
        eReal: Array.from(eReal),
        xGrid: Array.from(xGrid),
        coreStart,
        coreEnd,
        layers: layerBoundaries
    };
}

function computePowerIntegral(intensity, dx) {
    let power = 0;
    for (let i = 0; i < intensity.length; i++) {
        power += intensity[i];
    }
    return power * dx;
}

function computeAllModes(params, onProgress) {
    const {
        wavelength,
        layers,
        xMin,
        xMax,
        numPoints,
        polarization = 0,
        yMin = -3,
        yMax = 3,
        numY = 200
    } = params;

    if (wavelength <= 0) throw new Error('波长必须为正数');
    if (numPoints < 2) throw new Error('采样点数必须≥2');

    const k0 = 2 * Math.PI / wavelength;
    const numLayers = layers.length;
    if (numLayers < 3) throw new Error('至少需要3层');

    const nList = layers.map(l => ({ re: l.n, im: l.k || 0 }));
    const dList = [];
    for (let i = 1; i < numLayers - 1; i++) {
        const d = layers[i].d;
        dList.push(d === undefined || d === null ? 0.5 : Math.max(Math.abs(d), 1e-12));
    }

    const nValues = layers.map(l => l.n);
    const nClad = Math.max(nValues[0], nValues[numLayers - 1]);
    let nCore = nValues[1];
    for (let i = 2; i < numLayers - 1; i++) {
        if (nValues[i] > nCore) nCore = nValues[i];
    }
    if (nCore <= nClad) nCore = nClad + 0.01;

    if (onProgress) onProgress({ phase: 'scanning', progress: 0, message: '正在扫描本征模式...' });

    let allModes = [];
    try {
        allModes = scanModes(nList, dList, k0, polarization, nClad, nCore, 2000);
    } catch (e) {
        allModes = [];
    }

    if (onProgress) onProgress({ phase: 'scanning', progress: 100, message: `发现 ${allModes.length} 个导模`, modesFound: allModes });

    const dx = (xMax - xMin) / (numPoints - 1);
    const xGrid = new Float64Array(numPoints);
    for (let i = 0; i < numPoints; i++) {
        xGrid[i] = xMin + i * dx;
    }

    const numX = Math.min(numPoints, 600);
    const dx2d = (xMax - xMin) / (numX - 1);
    const xGrid2D = new Float64Array(numX);
    for (let i = 0; i < numX; i++) {
        xGrid2D[i] = xMin + i * dx2d;
    }

    const modesData = [];
    for (let m = 0; m < allModes.length; m++) {
        const neff = allModes[m];
        const beta = neff * k0;

        if (onProgress) onProgress({
            phase: 'computing_field',
            progress: Math.round((m / allModes.length) * 100),
            message: `计算模式 ${m} 场分布 (n_eff=${neff.toFixed(6)})...`,
            currentMode: m
        });

        const field1D = computeFieldProfile(nList, dList, k0, beta, polarization, xGrid);
        const field1D_2D = computeFieldProfile(nList, dList, k0, beta, polarization, xGrid2D);

        const powerIntegral = computePowerIntegral(field1D.intensity, dx);

        const dy = (yMax - yMin) / (numY - 1);
        const intensity2D = new Float64Array(numX * numY);
        for (let j = 0; j < numY; j++) {
            const y = yMin + j * dy;
            const gaussianDecay = Math.exp(-(y * y) / 4.0);
            for (let i = 0; i < numX; i++) {
                intensity2D[j * numX + i] = field1D_2D.intensity[i] * gaussianDecay;
            }
        }
        let max2D = 0;
        for (let i = 0; i < intensity2D.length; i++) {
            if (intensity2D[i] > max2D) max2D = intensity2D[i];
        }
        if (max2D > 0) {
            for (let i = 0; i < intensity2D.length; i++) {
                intensity2D[i] /= max2D;
            }
        }

        modesData.push({
            modeIndex: m,
            neff,
            beta,
            intensity: Array.from(field1D.intensity),
            eReal: Array.from(field1D.eReal),
            intensity2D: Array.from(intensity2D),
            powerIntegral,
            peakIntensity: 1.0
        });
    }

    if (onProgress) onProgress({ phase: 'done', progress: 100, message: '计算完成' });

    const layerBoundaries = [];
    let lb_cum = 0;
    layerBoundaries.push({ x: null, n: layers[0].n, name: layers[0].name || '衬底' });
    for (let i = 1; i < numLayers - 1; i++) {
        layerBoundaries.push({
            x: lb_cum,
            d: dList[i - 1],
            n: layers[i].n,
            name: layers[i].name || `层${i}`
        });
        lb_cum += dList[i - 1];
    }
    layerBoundaries.push({ x: null, n: layers[numLayers - 1].n, name: layers[numLayers - 1].name || '覆盖层' });

    return {
        modes: modesData,
        modesFound: allModes,
        polarization: polarization === 0 ? 'TE' : 'TM',
        wavelength,
        k0,
        xMin,
        xMax,
        numPoints,
        dx,
        numX,
        numY,
        yMin,
        yMax,
        coreStart: 0.0,
        coreEnd: lb_cum,
        nClad,
        nCore,
        layers: layerBoundaries,
        xGrid: Array.from(xGrid)
    };
}

module.exports = {
    computeWaveguide,
    computeAllModes,
    scanModes,
    Complex,
    sinc_series,
    safe_sin_over_z,
    safe_kx,
    computeFieldProfile
};
