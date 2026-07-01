/**
 * AETHER - Digital Modulation Analyzer
 * Core Simulation and Visualisation Engine
 */

// Math helpers
Math.sinc = function(x) {
    if (x === 0) return 1.0;
    const piX = Math.PI * x;
    return Math.sin(piX) / piX;
};

// Error function approximation (Abramowitz & Stegun)
function erfc(x) {
    if (x < 0) return 2 - erfc(-x);
    const t = 1.0 / (1.0 + 0.5 * Math.abs(x));
    const ans = t * Math.exp(-x * x - 1.26551223 + t * (1.00002368 +
            t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
            t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 +
            t * (-0.82215223 + t * 0.17087277)))))))));
    return ans;
}

function qFunc(x) {
    return 0.5 * erfc(x / Math.sqrt(2));
}

// Zeroth-order Modified Bessel function of the first kind (for Rician PDF)
function besselI0(x) {
    const ax = Math.abs(x);
    if (ax < 3.75) {
        const y = (x / 3.75) * (x / 3.75);
        return 1.0 + y * (3.5156229 + y * (3.0899424 + y * (1.2067492 + y * (0.2659732 + y * (0.0360768 + y * 0.0045813)))));
    } else {
        const y = 3.75 / ax;
        return (Math.exp(ax) / Math.sqrt(ax)) * (0.39894228 + y * (0.01328592 + y * (0.00225319 + y * (-0.00157565 + y * (0.00916281 + y * (-0.02057706 + y * (0.02635537 + y * (-0.01647633 + y * 0.00392377))))))));
    }
}

// Cooley-Tukey Radix-2 FFT (Complex in-place)
function fft(re, im) {
    const n = re.length;
    if (n <= 1) return;
    
    const reEven = new Float64Array(n / 2);
    const imEven = new Float64Array(n / 2);
    const reOdd = new Float64Array(n / 2);
    const imOdd = new Float64Array(n / 2);
    
    for (let i = 0; i < n / 2; i++) {
        reEven[i] = re[2 * i];
        imEven[i] = im[2 * i];
        reOdd[i] = re[2 * i + 1];
        imOdd[i] = im[2 * i + 1];
    }
    
    fft(reEven, imEven);
    fft(reOdd, imOdd);
    
    for (let k = 0; k < n / 2; k++) {
        const theta = -2 * Math.PI * k / n;
        const wRe = Math.cos(theta);
        const wIm = Math.sin(theta);
        
        const tRe = wRe * reOdd[k] - wIm * imOdd[k];
        const tIm = wRe * imOdd[k] + wIm * reOdd[k];
        
        re[k] = reEven[k] + tRe;
        im[k] = imEven[k] + tIm;
        re[k + n / 2] = reEven[k] - tRe;
        im[k + n / 2] = imEven[k] - tIm;
    }
}

// State variables
const state = {
    modulation: 'BPSK',
    channel: 'AWGN',
    snr: 10.0,
    ricianK: 5.0,
    pulseShape: 'RootRaisedCosine',
    rolloff: 0.35,
    numSymbols: 1000,
    zoomFactor: 1.2,
    activeTab: 'waveform',
    berPoints: [] // user accumulated simulated points {x: snr, y: ber, mod: modulation, channel: channel}
};

// Modulation constellations mapping (Gray-coded, normalized to Es=1)
const CONSTELLATIONS = {
    BPSK: {
        bitsPerSymbol: 1,
        symbols: [
            { bits: '0', i: -1, q: 0 },
            { bits: '1', i: 1, q: 0 }
        ],
        demodulate: (i, q) => {
            return i >= 0 ? { bits: '1', idx: 1 } : { bits: '0', idx: 0 };
        }
    },
    QPSK: {
        bitsPerSymbol: 2,
        symbols: [
            { bits: '00', i: -1 / Math.sqrt(2), q: -1 / Math.sqrt(2) },
            { bits: '01', i: -1 / Math.sqrt(2), q: 1 / Math.sqrt(2) },
            { bits: '11', i: 1 / Math.sqrt(2), q: 1 / Math.sqrt(2) },
            { bits: '10', i: 1 / Math.sqrt(2), q: -1 / Math.sqrt(2) }
        ],
        demodulate: (i, q) => {
            const b0 = i >= 0 ? '1' : '0';
            const b1 = q >= 0 ? '1' : '0';
            const bits = b0 + b1;
            // find index
            const idx = CONSTELLATIONS.QPSK.symbols.findIndex(s => s.bits === bits);
            return { bits, idx };
        }
    },
    '8PSK': {
        bitsPerSymbol: 3,
        symbols: Array.from({ length: 8 }, (_, k) => {
            const angle = k * Math.PI / 4;
            const grayCodes = ['000', '001', '011', '010', '110', '111', '101', '100'];
            return {
                bits: grayCodes[k],
                i: Math.cos(angle),
                q: Math.sin(angle)
            };
        }),
        demodulate: (i, q) => {
            let angle = Math.atan2(q, i);
            if (angle < 0) angle += 2 * Math.PI;
            // Round to nearest multiple of pi/4
            const k = Math.round(angle / (Math.PI / 4)) % 8;
            const grayCodes = ['000', '001', '011', '010', '110', '111', '101', '100'];
            return { bits: grayCodes[k], idx: k };
        }
    },
    '16QAM': {
        bitsPerSymbol: 4,
        symbols: (() => {
            const list = [];
            const levels = [-3, -1, 1, 3];
            const gray2 = ['00', '01', '11', '10'];
            const norm = Math.sqrt(10); // sqrt(average power 10)
            
            for (let r = 0; r < 4; r++) {
                for (let c = 0; c < 4; c++) {
                    list.push({
                        bits: gray2[r] + gray2[c],
                        i: levels[r] / norm,
                        q: levels[c] / norm
                    });
                }
            }
            return list;
        })(),
        demodulate: (i, q) => {
            const norm = Math.sqrt(10);
            const rI = i * norm;
            const rQ = q * norm;
            
            const slice = (val) => {
                if (val >= 2) return { bits: '10', coord: 3 };
                if (val >= 0) return { bits: '11', coord: 1 };
                if (val >= -2) return { bits: '01', coord: -1 };
                return { bits: '00', coord: -3 };
            };
            
            const sI = slice(rI);
            const sQ = slice(rQ);
            const bits = sI.bits + sQ.bits;
            
            const idx = CONSTELLATIONS['16QAM'].symbols.findIndex(s => s.bits === bits);
            return { bits, idx };
        }
    },
    '64QAM': {
        bitsPerSymbol: 6,
        symbols: (() => {
            const list = [];
            const levels = [-7, -5, -3, -1, 1, 3, 5, 7];
            const gray3 = ['000', '001', '011', '010', '110', '111', '101', '100'];
            const norm = Math.sqrt(42); // sqrt(average power 42)
            
            for (let r = 0; r < 8; r++) {
                for (let c = 0; c < 8; c++) {
                    list.push({
                        bits: gray3[r] + gray3[c],
                        i: levels[r] / norm,
                        q: levels[c] / norm
                    });
                }
            }
            return list;
        })(),
        demodulate: (i, q) => {
            const norm = Math.sqrt(42);
            const rI = i * norm;
            const rQ = q * norm;
            
            const slice = (val) => {
                if (val >= 6) return '100';
                if (val >= 4) return '101';
                if (val >= 2) return '111';
                if (val >= 0) return '110';
                if (val >= -2) return '010';
                if (val >= -4) return '011';
                if (val >= -6) return '001';
                return '000';
            };
            
            const bits = slice(rI) + slice(rQ);
            const idx = CONSTELLATIONS['64QAM'].symbols.findIndex(s => s.bits === bits);
            return { bits, idx };
        }
    }
};

// Raised Cosine Filter Taps Generator
function raisedCosineFilter(taps, L, alpha) {
    const h = [];
    const limit = Math.floor(taps / 2);
    for (let i = -limit; i <= limit; i++) {
        const t = i / L;
        if (t === 0) {
            h.push(1.0);
        } else if (Math.abs(2 * alpha * t) === 1) {
            h.push((Math.PI / 4) * Math.sinc(t));
        } else {
            h.push(Math.sinc(t) * Math.cos(Math.PI * alpha * t) / (1 - 4 * alpha * alpha * t * t));
        }
    }
    // Normalize filter energy to 1
    const energy = Math.sqrt(h.reduce((sum, val) => sum + val * val, 0));
    return h.map(val => val / energy);
}

// Root Raised Cosine Filter Taps Generator
function rootRaisedCosineFilter(taps, L, alpha) {
    const h = [];
    const limit = Math.floor(taps / 2);
    for (let i = -limit; i <= limit; i++) {
        const t = i / L;
        if (t === 0) {
            h.push(1.0 - alpha + 4 * alpha / Math.PI);
        } else if (Math.abs(4 * alpha * t) === 1) {
            h.push((alpha / Math.sqrt(2)) * ((1 + 2 / Math.PI) * Math.sin(Math.PI / (4 * alpha)) + (1 - 2 / Math.PI) * Math.cos(Math.PI / (4 * alpha))));
        } else {
            const num = Math.sin(Math.PI * t * (1 - alpha)) + 4 * alpha * t * Math.cos(Math.PI * t * (1 + alpha));
            const den = Math.PI * t * (1 - 16 * alpha * alpha * t * t);
            h.push(num / den);
        }
    }
    const energy = Math.sqrt(h.reduce((sum, val) => sum + val * val, 0));
    return h.map(val => val / energy);
}

// Generate pulse-shaping filter based on selection
function getFilterTaps(type, L, alpha) {
    const taps = 8 * L + 1; // 8 symbol intervals span
    if (type === 'Rectangular') {
        const h = new Array(L).fill(1 / Math.sqrt(L));
        // pad with zeros to match centering
        const limit = Math.floor(taps / 2);
        const fullH = new Array(taps).fill(0);
        for (let i = 0; i < L; i++) {
            fullH[limit - Math.floor(L/2) + i] = 1 / Math.sqrt(L);
        }
        return fullH;
    } else if (type === 'RaisedCosine') {
        return raisedCosineFilter(taps, L, alpha);
    } else {
        return rootRaisedCosineFilter(taps, L, alpha);
    }
}

// Box-Muller Gaussian Noise Generator
function randomNormal(mean = 0, std = 1) {
    const u1 = Math.random();
    const u2 = Math.random();
    if (u1 === 0) return randomNormal(mean, std); // avoid log(0)
    const z0 = Math.sqrt(-2.0 * Math.log(u1)) * Math.cos(2.0 * Math.PI * u2);
    return z0 * std + mean;
}

// Simulation results holder
let simResults = null;

// Run Simulation Core
function runSimulation() {
    const modConfig = CONSTELLATIONS[state.modulation];
    const bps = modConfig.bitsPerSymbol;
    const N = state.numSymbols;
    
    // 1. Generate random bits
    const totalBits = N * bps;
    const txBits = [];
    for (let i = 0; i < totalBits; i++) {
        txBits.push(Math.random() >= 0.5 ? 1 : 0);
    }
    
    // 2. Map bits to symbols
    const txSymbols = [];
    const txIdealSymbols = [];
    for (let i = 0; i < N; i++) {
        let bitStr = '';
        for (let b = 0; b < bps; b++) {
            bitStr += txBits[i * bps + b];
        }
        const symInfo = modConfig.symbols.find(s => s.bits === bitStr);
        txSymbols.push({ i: symInfo.i, q: symInfo.q, bits: bitStr });
        txIdealSymbols.push(symInfo);
    }
    
    // Calculate noise variance based on SNR
    // Es = 1 (normalized constellation). SNR = Es / N0.
    // Total noise power N0 = 2 * sigma^2 (one dimension sigma^2)
    // SNR = 1 / (2 * sigma^2) => sigma^2 = 1 / (2 * SNR_linear)
    const snrLinear = Math.pow(10, state.snr / 10.0);
    const noiseStd = Math.sqrt(1.0 / (2.0 * snrLinear));
    
    // 3. Channel Simulation (Fading + Noise)
    const rxSymbols = [];
    const hCoeffs = []; // channel coefficients
    
    for (let i = 0; i < N; i++) {
        let h_i = 1.0;
        let h_q = 0.0;
        
        if (state.channel === 'Rayleigh') {
            // Complex Gaussian with variance 1: h_i, h_q ~ N(0, 0.5)
            h_i = randomNormal(0, Math.sqrt(0.5));
            h_q = randomNormal(0, Math.sqrt(0.5));
        } else if (state.channel === 'Rician') {
            // K parameter is ratio of direct path to diffuse path
            // Mean (direct path): s = sqrt(K / (K + 1))
            // Diffuse variance: sigma_diff^2 = 1 / (2 * (K + 1)) per dimension
            const K = state.ricianK;
            const direct = Math.sqrt(K / (K + 1));
            const diffStd = Math.sqrt(1.0 / (2.0 * (K + 1)));
            h_i = direct + randomNormal(0, diffStd);
            h_q = randomNormal(0, diffStd); // assumes direct path is real-aligned
        }
        
        hCoeffs.push({ i: h_i, q: h_q });
        
        // Channel effect: y = h * x + noise
        const tx_i = txSymbols[i].i;
        const tx_q = txSymbols[i].q;
        
        const faded_i = tx_i * h_i - tx_q * h_q;
        const faded_q = tx_i * h_q + tx_q * h_i;
        
        // Add AWGN noise
        const n_i = randomNormal(0, noiseStd);
        const n_q = randomNormal(0, noiseStd);
        
        const r_i = faded_i + n_i;
        const r_q = faded_q + n_q;
        
        // Equalization (Perfect CSI: divide by h)
        const hMagSq = h_i * h_i + h_q * h_q;
        const eq_i = (r_i * h_i + r_q * h_q) / hMagSq;
        const eq_q = (r_q * h_i - r_i * h_q) / hMagSq;
        
        rxSymbols.push({ i: eq_i, q: eq_q });
    }
    
    // 4. Demodulation
    const rxBits = [];
    let bitErrors = 0;
    let symErrors = 0;
    let sumErrorMagSq = 0;
    let peakErrorMagSq = 0;
    
    for (let i = 0; i < N; i++) {
        const rx = rxSymbols[i];
        const txIdeal = txIdealSymbols[i];
        
        const demod = modConfig.demodulate(rx.i, rx.q);
        const decodedBits = demod.bits;
        
        // Compute bit errors
        const txBitsStr = txIdeal.bits;
        for (let b = 0; b < bps; b++) {
            const rxBitVal = parseInt(decodedBits[b]);
            const txBitVal = parseInt(txBitsStr[b]);
            rxBits.push(rxBitVal);
            if (rxBitVal !== txBitVal) {
                bitErrors++;
            }
        }
        
        // Symbol error
        if (decodedBits !== txBitsStr) {
            symErrors++;
        }
        
        // EVM metrics
        const err_i = rx.i - txIdeal.i;
        const err_q = rx.q - txIdeal.q;
        const errMagSq = err_i * err_i + err_q * err_q;
        sumErrorMagSq += errMagSq;
        if (errMagSq > peakErrorMagSq) {
            peakErrorMagSq = errMagSq;
        }
    }
    
    const simulatedBer = bitErrors / totalBits;
    
    // EVM: average symbol power is normalized to 1, so RMS EVM is sqrt(mean(error_mag_sq))
    const rmsEvm = Math.sqrt(sumErrorMagSq / N) * 100.0;
    const peakEvm = Math.sqrt(peakErrorMagSq) * 100.0;
    
    // 5. Waveform & Eye Diagram Generation
    const L = 8; // Oversampling
    const upsampledTxRe = new Float64Array(N * L);
    const upsampledTxIm = new Float64Array(N * L);
    const upsampledRxRe = new Float64Array(N * L);
    const upsampledRxIm = new Float64Array(N * L);
    
    for (let i = 0; i < N; i++) {
        upsampledTxRe[i * L] = txSymbols[i].i;
        upsampledTxIm[i * L] = txSymbols[i].q;
        
        upsampledRxRe[i * L] = rxSymbols[i].i;
        upsampledRxIm[i * L] = rxSymbols[i].q;
    }
    
    // Apply pulse-shaping filter
    const filter = getFilterTaps(state.pulseShape, L, state.rolloff);
    const filteredTxRe = convolve(upsampledTxRe, filter);
    const filteredTxIm = convolve(upsampledTxIm, filter);
    const filteredRxRe = convolve(upsampledRxRe, filter);
    const filteredRxIm = convolve(upsampledRxIm, filter);
    
    // 6. Spectral Analysis (PSD) via FFT on Transmit signal
    // Take a segment of 1024 samples from the middle of the waveform to avoid transients
    const nfft = 1024;
    const psdRe = new Float64Array(nfft);
    const psdIm = new Float64Array(nfft);
    
    const startIdx = Math.max(0, Math.floor((filteredTxRe.length - nfft) / 2));
    for (let i = 0; i < nfft; i++) {
        psdRe[i] = filteredTxRe[startIdx + i];
        psdIm[i] = filteredTxIm[startIdx + i];
    }
    
    // Apply Hamming window
    for (let i = 0; i < nfft; i++) {
        const w = 0.54 - 0.46 * Math.cos(2 * Math.PI * i / (nfft - 1));
        psdRe[i] *= w;
        psdIm[i] *= w;
    }
    
    fft(psdRe, psdIm);
    
    // Power spectrum in dB (and FFT Shifted)
    const psdDb = new Array(nfft);
    const shift = nfft / 2;
    for (let i = 0; i < nfft; i++) {
        const magSq = psdRe[i] * psdRe[i] + psdIm[i] * psdIm[i];
        const db = 10 * Math.log10(magSq + 1e-12);
        // FFT shift index
        const destIdx = (i + shift) % nfft;
        psdDb[destIdx] = db;
    }
    
    // Normalize PSD peak to 0 dB
    const maxPsd = Math.max(...psdDb);
    const normPsdDb = psdDb.map(val => val - maxPsd);
    
    simResults = {
        txBits,
        rxBits,
        txSymbols,
        rxSymbols,
        bitErrors,
        simulatedBer,
        rmsEvm,
        peakEvm,
        waveTxRe: filteredTxRe,
        waveTxIm: filteredTxIm,
        waveRxRe: filteredRxRe,
        waveRxIm: filteredRxIm,
        psdDb: normPsdDb,
        nfft
    };
    
    // Accumulate history point for the BER plot
    updateBerHistory(state.snr, simulatedBer);
    
    // Update metrics UI
    updateMetricsUI();
    
    // Trigger Canvas Drawings
    drawConstellation();
    drawWaveformOrEye();
    
    // Trigger Chart.js Updates
    updateBerChart();
    updatePsdChart();
}

// 1D Convolution Helper
function convolve(signal, filter) {
    const n = signal.length;
    const m = filter.length;
    const out = new Float64Array(n);
    const halfM = Math.floor(m / 2);
    
    for (let i = 0; i < n; i++) {
        let sum = 0;
        for (let j = 0; j < m; j++) {
            const sigIdx = i - j + halfM;
            if (sigIdx >= 0 && sigIdx < n) {
                sum += signal[sigIdx] * filter[j];
            }
        }
        out[i] = sum;
    }
    return out;
}

// Keep track of user's simulated points
function updateBerHistory(snr, ber) {
    // Check if we already have a point close to this SNR for current mod/channel
    const key = `${state.modulation}_${state.channel}`;
    let group = state.berPoints.find(g => g.key === key);
    if (!group) {
        group = { key, mod: state.modulation, channel: state.channel, points: [] };
        state.berPoints.push(group);
    }
    
    // Remove if there's an existing point for the exact same SNR (within 0.1 dB)
    group.points = group.points.filter(p => Math.abs(p.x - snr) > 0.1);
    
    // We only add points if BER is non-zero (so it renders correctly on log scale)
    // or add a very low value like 1e-6 if it's 0 so the user knows it's 0.
    const displayBer = ber === 0 ? 1e-6 : ber;
    
    group.points.push({ x: snr, y: displayBer, actualZero: ber === 0 });
    // sort points by SNR
    group.points.sort((a, b) => a.x - b.x);
}

// Theoretical BER Curves calculation
function getTheoreticalBerCurve(modulation, channel, K_factor) {
    const snrDbRange = [];
    for (let db = 0; db <= 30; db += 0.5) {
        snrDbRange.push(db);
    }
    
    return snrDbRange.map(db => {
        const snrLinear = Math.pow(10, db / 10.0);
        let ber = 0;
        
        if (channel === 'AWGN') {
            ber = theoreticalBerAwgn(modulation, snrLinear);
        } else if (channel === 'Rayleigh') {
            ber = theoreticalBerRayleigh(modulation, snrLinear);
        } else if (channel === 'Rician') {
            ber = theoreticalBerRician(modulation, snrLinear, K_factor);
        }
        
        return { x: db, y: Math.max(1e-6, ber) };
    });
}

function theoreticalBerAwgn(mod, snrLinear) {
    switch (mod) {
        case 'BPSK':
            return qFunc(Math.sqrt(2 * snrLinear));
        case 'QPSK':
            // Eb/N0 = SNR / 2
            return qFunc(Math.sqrt(2 * (snrLinear / 2.0)));
        case '8PSK': {
            const ps = 2 * qFunc(Math.sqrt(2 * snrLinear) * Math.sin(Math.PI / 8));
            return ps / 3;
        }
        case '16QAM':
            return (3 / 4) * qFunc(Math.sqrt(snrLinear / 5.0));
        case '64QAM':
            return (7 / 12) * qFunc(Math.sqrt(snrLinear / 21.0));
        default:
            return 0;
    }
}

function theoreticalBerRayleigh(mod, snrLinear) {
    // Numerical integration of AWGN BER over Rayleigh channel power gain (exponential distribution)
    let sum = 0;
    const steps = 150;
    const max_x = 12; // covering exponential tail
    const dx = max_x / steps;
    
    for (let i = 0; i < steps; i++) {
        const x = (i + 0.5) * dx;
        const p_x = Math.exp(-x);
        const snr_eff = x * snrLinear;
        const ber_awgn = theoreticalBerAwgn(mod, snr_eff);
        sum += ber_awgn * p_x * dx;
    }
    return sum;
}

function theoreticalBerRician(mod, snrLinear, K) {
    if (K === 0) return theoreticalBerRayleigh(mod, snrLinear);
    
    let sum = 0;
    const steps = 150;
    const max_x = 12;
    const dx = max_x / steps;
    
    for (let i = 0; i < steps; i++) {
        const x = (i + 0.5) * dx;
        // Rician PDF of channel power gain x for mean power = 1
        const arg = 2 * Math.sqrt(K * (K + 1) * x);
        const p_x = (K + 1) * Math.exp(-K - (K + 1) * x) * besselI0(arg);
        const snr_eff = x * snrLinear;
        const ber_awgn = theoreticalBerAwgn(mod, snr_eff);
        sum += ber_awgn * p_x * dx;
    }
    return sum;
}

// ----------------------------------------------------
// CANVAS GRAPHICS RENDERING
// ----------------------------------------------------

// Constellation Canvas Rendering
function drawConstellation() {
    const canvas = document.getElementById('constellation-canvas');
    if (!canvas) return;
    const ctx = canvas.getContext('2d');
    
    // Set internal size to match CSS display size (supports high DPI)
    const rect = canvas.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    canvas.width = rect.width * dpr;
    canvas.height = rect.height * dpr;
    ctx.scale(dpr, dpr);
    
    const w = rect.width;
    const h = rect.height;
    const center = { x: w / 2, y: h / 2 };
    const radius = Math.min(w, h) * 0.4;
    
    // Clear
    ctx.fillStyle = '#0b0d19';
    ctx.fillRect(0, 0, w, h);
    
    // Draw grid
    ctx.strokeStyle = 'rgba(255, 255, 255, 0.05)';
    ctx.lineWidth = 1;
    
    // Circles
    const zoom = state.zoomFactor;
    const gridTicks = [-1.5, -1.0, -0.5, 0, 0.5, 1.0, 1.5];
    
    // Circular bounds
    ctx.beginPath();
    ctx.arc(center.x, center.y, radius, 0, 2 * Math.PI);
    ctx.stroke();
    
    ctx.beginPath();
    ctx.arc(center.x, center.y, radius * 0.5, 0, 2 * Math.PI);
    ctx.stroke();
    
    // Crosshairs
    ctx.strokeStyle = 'rgba(255, 255, 255, 0.15)';
    ctx.beginPath();
    ctx.moveTo(0, center.y);
    ctx.lineTo(w, center.y);
    ctx.moveTo(center.x, 0);
    ctx.lineTo(center.x, h);
    ctx.stroke();
    
    // Axis Labels
    ctx.fillStyle = 'rgba(255, 255, 255, 0.3)';
    ctx.font = '10px Inter';
    ctx.fillText('In-Phase (I)', w - 70, center.y - 8);
    ctx.fillText('Quadrature (Q)', center.x + 8, 15);
    
    // Transform coordinates from symbol domain (-zoom to +zoom) to canvas pixels
    const toPixels = (val, isY) => {
        if (isY) {
            return center.y - (val / zoom) * radius;
        } else {
            return center.x + (val / zoom) * radius;
        }
    };
    
    // Draw received symbols as faint cyan points
    if (simResults && simResults.rxSymbols) {
        ctx.fillStyle = 'rgba(0, 242, 254, 0.25)';
        for (let i = 0; i < simResults.rxSymbols.length; i++) {
            const rx = simResults.rxSymbols[i];
            const px = toPixels(rx.i, false);
            const py = toPixels(rx.q, true);
            
            ctx.beginPath();
            ctx.arc(px, py, 2, 0, 2 * Math.PI);
            ctx.fill();
        }
    }
    
    // Draw ideal symbols as magenta crosses/dots
    const modConfig = CONSTELLATIONS[state.modulation];
    ctx.fillStyle = '#ff007f';
    ctx.strokeStyle = '#ff007f';
    ctx.lineWidth = 1.5;
    
    modConfig.symbols.forEach(sym => {
        const px = toPixels(sym.i, false);
        const py = toPixels(sym.q, true);
        
        // Circle
        ctx.beginPath();
        ctx.arc(px, py, 5, 0, 2 * Math.PI);
        ctx.fill();
        
        // Outer ring for focus
        ctx.strokeStyle = 'rgba(255, 0, 127, 0.5)';
        ctx.beginPath();
        ctx.arc(px, py, 9, 0, 2 * Math.PI);
        ctx.stroke();
        
        // Symbol bit text label
        ctx.fillStyle = '#ffffff';
        ctx.font = 'bold 9px JetBrains Mono';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        ctx.fillText(sym.bits, px, py - 16);
    });
}

// Waveform or Eye Diagram Canvas Rendering
function drawWaveformOrEye() {
    if (state.activeTab === 'waveform') {
        drawTimeDomainWaveform();
    } else {
        drawEyeDiagram();
    }
}

// Time-domain Waveform Drawing
function drawTimeDomainWaveform() {
    const canvas = document.getElementById('waveform-canvas');
    if (!canvas) return;
    const ctx = canvas.getContext('2d');
    
    const rect = canvas.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    canvas.width = rect.width * dpr;
    canvas.height = rect.height * dpr;
    ctx.scale(dpr, dpr);
    
    const w = rect.width;
    const h = rect.height;
    
    ctx.fillStyle = '#0b0d19';
    ctx.fillRect(0, 0, w, h);
    
    if (!simResults) return;
    
    const L = 8; // oversampling factor
    // We only display the first 40 symbols to keep the waveform legible and beautiful
    const numSymbolsToDisplay = 30;
    const numSamples = numSymbolsToDisplay * L;
    
    const txRe = simResults.waveTxRe.subarray(0, numSamples);
    const txIm = simResults.waveTxIm.subarray(0, numSamples);
    const rxRe = simResults.waveRxRe.subarray(0, numSamples);
    const rxIm = simResults.waveRxIm.subarray(0, numSamples);
    
    // Draw Center Line
    ctx.strokeStyle = 'rgba(255, 255, 255, 0.05)';
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(0, h/2);
    ctx.lineTo(w, h/2);
    ctx.stroke();
    
    // Draw Symbol boundaries
    ctx.strokeStyle = 'rgba(255, 255, 255, 0.03)';
    for (let i = 0; i < numSymbolsToDisplay; i++) {
        const x = (i * L / numSamples) * w;
        ctx.beginPath();
        ctx.moveTo(x, 0);
        ctx.lineTo(x, h);
        ctx.stroke();
    }
    
    // Scaling
    const maxVal = 1.8;
    const toY = (val) => {
        return h/2 - (val / maxVal) * (h/2 * 0.85);
    };
    
    // Draw Received Waveform (I - Cyan, Q - Purple, faint)
    ctx.lineWidth = 1;
    // In-Phase received
    ctx.strokeStyle = 'rgba(0, 242, 254, 0.4)';
    ctx.beginPath();
    for (let i = 0; i < numSamples; i++) {
        const x = (i / (numSamples - 1)) * w;
        const y = toY(rxRe[i]);
        if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.stroke();
    
    // Quadrature received
    ctx.strokeStyle = 'rgba(157, 78, 221, 0.4)';
    ctx.beginPath();
    for (let i = 0; i < numSamples; i++) {
        const x = (i / (numSamples - 1)) * w;
        const y = toY(rxIm[i]);
        if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.stroke();
    
    // Draw Ideal Transmit Waveform (I - Bright Cyan, Q - Bright Purple, thick)
    ctx.lineWidth = 2.5;
    // In-phase Tx
    ctx.strokeStyle = '#00f2fe';
    ctx.beginPath();
    for (let i = 0; i < numSamples; i++) {
        const x = (i / (numSamples - 1)) * w;
        const y = toY(txRe[i]);
        if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.stroke();
    
    // Quadrature Tx
    ctx.strokeStyle = '#9d4edd';
    ctx.beginPath();
    for (let i = 0; i < numSamples; i++) {
        const x = (i / (numSamples - 1)) * w;
        const y = toY(txIm[i]);
        if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.stroke();
    
    // Legend labels
    ctx.fillStyle = '#ffffff';
    ctx.font = '10px Inter';
    ctx.textAlign = 'left';
    ctx.fillText('I Component (In-Phase)', 15, 20);
    ctx.fillStyle = '#00f2fe';
    ctx.fillRect(115, 12, 10, 8);
    
    ctx.fillStyle = '#ffffff';
    ctx.fillText('Q Component (Quadrature)', 15, 36);
    ctx.fillStyle = '#9d4edd';
    ctx.fillRect(135, 28, 10, 8);
}

// Eye Diagram Drawing
function drawEyeDiagram() {
    const canvas = document.getElementById('eye-canvas');
    if (!canvas) return;
    const ctx = canvas.getContext('2d');
    
    const rect = canvas.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    canvas.width = rect.width * dpr;
    canvas.height = rect.height * dpr;
    ctx.scale(dpr, dpr);
    
    const w = rect.width;
    const h = rect.height;
    
    ctx.fillStyle = '#0b0d19';
    ctx.fillRect(0, 0, w, h);
    
    if (!simResults) return;
    
    // Draw grid
    ctx.strokeStyle = 'rgba(255, 255, 255, 0.05)';
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(w/2, 0); ctx.lineTo(w/2, h);
    ctx.moveTo(0, h/2); ctx.lineTo(w, h/2);
    ctx.stroke();
    
    const L = 8; // samples per symbol
    const traceLen = 2 * L; // 2 symbol periods eye width
    const signalRe = simResults.waveRxRe;
    const signalIm = simResults.waveRxIm;
    
    // Scaling
    const maxVal = 1.8;
    const toY = (val) => {
        return h/2 - (val / maxVal) * (h/2 * 0.85);
    };
    
    // Trace through all symbols, overlaying segments
    ctx.lineWidth = 1;
    ctx.strokeStyle = 'rgba(0, 242, 254, 0.15)'; // faint cyan eye trace
    
    // Start after filter transients
    const filterDelay = 4 * L;
    const endSample = signalRe.length - traceLen - filterDelay;
    
    for (let offset = filterDelay; offset < endSample; offset += L) {
        ctx.beginPath();
        for (let i = 0; i <= traceLen; i++) {
            const sampleIdx = offset + i;
            const x = (i / traceLen) * w;
            const y = toY(signalRe[sampleIdx]);
            if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.stroke();
    }
    
    // Draw helper text
    ctx.fillStyle = '#ffffff';
    ctx.font = '10px Inter';
    ctx.textAlign = 'left';
    ctx.fillText('Eye Diagram (I channel traces)', 15, 20);
}

// ----------------------------------------------------
// CHART.JS PLOTS INTEGRATION
// ----------------------------------------------------

let berChart = null;
let psdChart = null;

function initCharts() {
    // 1. BER Chart
    const berCtx = document.getElementById('ber-chart').getContext('2d');
    
    berChart = new Chart(berCtx, {
        type: 'line',
        data: {
            datasets: []
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            animation: {
                duration: 200
            },
            plugins: {
                legend: {
                    position: 'top',
                    labels: {
                        color: '#8e9bb5',
                        font: { family: 'Inter', size: 10 }
                    }
                },
                tooltip: {
                    callbacks: {
                        label: function(context) {
                            return `${context.dataset.label}: SNR=${context.parsed.x}dB, BER=${context.parsed.y.toExponential(3)}`;
                        }
                    }
                }
            },
            scales: {
                x: {
                    type: 'linear',
                    title: {
                        display: true,
                        text: 'SNR (Es/N0) [dB]',
                        color: '#8e9bb5',
                        font: { family: 'Outfit', size: 11, weight: 'bold' }
                    },
                    min: 0,
                    max: 30,
                    grid: { color: 'rgba(255,255,255,0.04)' },
                    ticks: { color: '#8e9bb5', font: { family: 'JetBrains Mono' } }
                },
                y: {
                    type: 'logarithmic',
                    title: {
                        display: true,
                        text: 'Bit Error Rate (BER)',
                        color: '#8e9bb5',
                        font: { family: 'Outfit', size: 11, weight: 'bold' }
                    },
                    min: 1e-6,
                    max: 1.0,
                    grid: { color: 'rgba(255,255,255,0.04)' },
                    ticks: {
                        color: '#8e9bb5',
                        font: { family: 'JetBrains Mono' },
                        callback: function(value) {
                            // Only draw standard powers of 10 to keep it clean
                            const exp = Math.log10(value);
                            if (Math.abs(exp - Math.round(exp)) < 1e-9) {
                                return `10^${Math.round(exp)}`;
                            }
                            return null;
                        }
                    }
                }
            }
        }
    });

    // 2. PSD Chart
    const psdCtx = document.getElementById('psd-chart').getContext('2d');
    
    psdChart = new Chart(psdCtx, {
        type: 'line',
        data: {
            labels: Array.from({ length: 1024 }, (_, i) => ((i - 512) / 512).toFixed(2)),
            datasets: [{
                label: 'Transmit PSD',
                data: [],
                borderColor: '#9d4edd',
                borderWidth: 1.5,
                backgroundColor: 'rgba(157, 78, 221, 0.05)',
                fill: true,
                pointRadius: 0
            }]
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            animation: false,
            plugins: {
                legend: { display: false }
            },
            scales: {
                x: {
                    title: {
                        display: true,
                        text: 'Normalized Frequency (f / symbol_rate)',
                        color: '#8e9bb5',
                        font: { family: 'Outfit', size: 11, weight: 'bold' }
                    },
                    grid: { color: 'rgba(255,255,255,0.04)' },
                    ticks: { color: '#8e9bb5', font: { family: 'JetBrains Mono' } }
                },
                y: {
                    title: {
                        display: true,
                        text: 'Power (dB)',
                        color: '#8e9bb5',
                        font: { family: 'Outfit', size: 11, weight: 'bold' }
                    },
                    min: -60,
                    max: 5,
                    grid: { color: 'rgba(255,255,255,0.04)' },
                    ticks: { color: '#8e9bb5', font: { family: 'JetBrains Mono' } }
                }
            }
        }
    });
}

function updateBerChart() {
    if (!berChart) return;
    
    // Clear and redraw datasets
    const datasets = [];
    
    // 1. Plot Theoretical Curve for current Modulation and Channel
    const theoCurve = getTheoreticalBerCurve(state.modulation, state.channel, state.ricianK);
    datasets.push({
        label: `Theoretical ${state.modulation} (${state.channel})`,
        data: theoCurve,
        borderColor: '#ff007f',
        borderWidth: 2,
        fill: false,
        pointRadius: 0,
        tension: 0.1
    });
    
    // 2. Plot Simulated Point History for current configuration
    const key = `${state.modulation}_${state.channel}`;
    const group = state.berPoints.find(g => g.key === key);
    if (group && group.points.length > 0) {
        datasets.push({
            label: `Simulated Points`,
            data: group.points,
            borderColor: '#00f2fe',
            backgroundColor: '#00f2fe',
            borderWidth: 0,
            pointRadius: 6,
            pointHoverRadius: 8,
            showLine: false // scatter
        });
    }
    
    berChart.data.datasets = datasets;
    berChart.update();
}

function updatePsdChart() {
    if (!psdChart || !simResults) return;
    
    psdChart.data.datasets[0].data = simResults.psdDb;
    psdChart.update();
}

// ----------------------------------------------------
// UI EVENT BINDINGS AND SYNCING
// ----------------------------------------------------

function updateMetricsUI() {
    const modConfig = CONSTELLATIONS[state.modulation];
    const bps = modConfig.bitsPerSymbol;
    const totalBits = state.numSymbols * bps;
    
    // Simulated SNR Eb/N0 calculation
    // Eb/N0 [dB] = SNR [dB] - 10 * log10(bps)
    const ebn0 = state.snr - 10 * Math.log10(bps);
    
    document.getElementById('metric-bits').innerText = totalBits.toLocaleString();
    document.getElementById('metric-errors').innerText = simResults.bitErrors.toLocaleString();
    
    // Handle very small BER exponent display beautifully
    const simulatedBerVal = simResults.simulatedBer;
    document.getElementById('metric-ber').innerText = simulatedBerVal === 0 ? "0.000e+0" : simulatedBerVal.toExponential(3);
    
    // Theoretical BER
    const snrLinear = Math.pow(10, state.snr / 10.0);
    let theoBerVal = 0;
    if (state.channel === 'AWGN') {
        theoBerVal = theoreticalBerAwgn(state.modulation, snrLinear);
    } else if (state.channel === 'Rayleigh') {
        theoBerVal = theoreticalBerRayleigh(state.modulation, snrLinear);
    } else if (state.channel === 'Rician') {
        theoBerVal = theoreticalBerRician(state.modulation, snrLinear, state.ricianK);
    }
    document.getElementById('metric-theo-ber').innerText = theoBerVal.toExponential(3);
    
    document.getElementById('metric-evm-rms').innerText = `${simResults.rmsEvm.toFixed(2)} %`;
    document.getElementById('metric-evm-peak').innerText = `${simResults.peakEvm.toFixed(2)} %`;
    document.getElementById('metric-ebn0').innerText = `${ebn0.toFixed(2)} dB`;
}

function setupEventListeners() {
    // Modulation selection buttons
    const modButtons = document.querySelectorAll('.mod-btn');
    modButtons.forEach(btn => {
        btn.addEventListener('click', () => {
            modButtons.forEach(b => b.classList.remove('active'));
            btn.classList.add('active');
            state.modulation = btn.getAttribute('data-mod');
            
            // Adjust zoom factor based on constellation grid to keep points clean
            if (state.modulation === '64QAM') {
                state.zoomFactor = 1.35;
            } else if (state.modulation === '16QAM') {
                state.zoomFactor = 1.25;
            } else {
                state.zoomFactor = 1.2;
            }
            
            runSimulation();
        });
    });

    // Channel type dropdown
    const channelSelect = document.getElementById('channel-type');
    const ricianGroup = document.getElementById('rician-k-group');
    channelSelect.addEventListener('change', (e) => {
        state.channel = e.target.value;
        if (state.channel === 'Rician') {
            ricianGroup.classList.remove('hidden');
        } else {
            ricianGroup.classList.add('hidden');
        }
        runSimulation();
    });

    // SNR Slider
    const snrSlider = document.getElementById('snr-slider');
    const snrValue = document.getElementById('snr-value');
    snrSlider.addEventListener('input', (e) => {
        state.snr = parseFloat(e.target.value);
        snrValue.innerText = `${state.snr.toFixed(1)} dB`;
        runSimulation();
    });

    // Rician K-factor slider
    const kSlider = document.getElementById('k-factor-slider');
    const kValue = document.getElementById('k-factor-value');
    kSlider.addEventListener('input', (e) => {
        state.ricianK = parseFloat(e.target.value);
        kValue.innerText = state.ricianK.toFixed(1);
        runSimulation();
    });

    // Filter type dropdown
    const filterSelect = document.getElementById('pulse-shape');
    const rolloffGroup = document.getElementById('rolloff-group');
    filterSelect.addEventListener('change', (e) => {
        state.pulseShape = e.target.value;
        if (state.pulseShape === 'Rectangular') {
            rolloffGroup.classList.add('hidden');
        } else {
            rolloffGroup.classList.remove('hidden');
        }
        runSimulation();
    });

    // Roll-off Slider
    const rolloffSlider = document.getElementById('rolloff-slider');
    const rolloffValue = document.getElementById('rolloff-value');
    rolloffSlider.addEventListener('input', (e) => {
        state.rolloff = parseFloat(e.target.value);
        rolloffValue.innerText = state.rolloff.toFixed(2);
        runSimulation();
    });

    // Symbols Slider
    const symbolsSlider = document.getElementById('symbols-slider');
    const symbolsValue = document.getElementById('symbols-value');
    symbolsSlider.addEventListener('input', (e) => {
        state.numSymbols = parseInt(e.target.value);
        symbolsValue.innerText = state.numSymbols;
        runSimulation();
    });

    // Zoom Buttons on Constellation
    document.getElementById('btn-zoom-in').addEventListener('click', () => {
        state.zoomFactor = Math.max(0.2, state.zoomFactor - 0.1);
        drawConstellation();
    });
    document.getElementById('btn-zoom-out').addEventListener('click', () => {
        state.zoomFactor = Math.min(3.0, state.zoomFactor + 0.1);
        drawConstellation();
    });
    document.getElementById('btn-zoom-reset').addEventListener('click', () => {
        if (state.modulation === '64QAM') {
            state.zoomFactor = 1.35;
        } else if (state.modulation === '16QAM') {
            state.zoomFactor = 1.25;
        } else {
            state.zoomFactor = 1.2;
        }
        drawConstellation();
    });

    // Clear BER history button
    document.getElementById('btn-clear-ber').addEventListener('click', () => {
        state.berPoints = [];
        updateBerChart();
    });

    // Force Resimulate Button
    document.getElementById('run-simulation-btn').addEventListener('click', () => {
        runSimulation();
    });

    // Tab buttons for Waveform vs Eye Diagram
    const tabButtons = document.querySelectorAll('.tab-btn');
    tabButtons.forEach(btn => {
        btn.addEventListener('click', () => {
            tabButtons.forEach(b => b.classList.remove('active'));
            btn.classList.add('active');
            
            state.activeTab = btn.getAttribute('data-tab');
            
            // Toggle active content divs
            document.getElementById('tab-waveform').classList.toggle('active', state.activeTab === 'waveform');
            document.getElementById('tab-eye').classList.toggle('active', state.activeTab === 'eye');
            
            drawWaveformOrEye();
        });
    });

    // Resize listener to redraw canvas configurations
    window.addEventListener('resize', () => {
        drawConstellation();
        drawWaveformOrEye();
    });
}

// Initial Launch
window.addEventListener('DOMContentLoaded', () => {
    initCharts();
    setupEventListeners();
    runSimulation();
});
