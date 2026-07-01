# Aether | Digital Modulation Analyzer
Aether is an interactive, web-based digital communications systems simulator and analyzer. It models and visualizes transceiver architectures, pulse-shaping filters, channel models, and diagnostic statistics for common digital modulation schemes in real time.
## 🚀 Live Demo
Once deployed to Vercel, insert your deployment URL here: `https://your-deployment-url.vercel.app/`
---
## 🛠️ Key Features
### 1. Supported Modulations
* **BPSK** (Binary Phase Shift Keying - 1 bit/symbol)
* **QPSK** (Quadrature Phase Shift Keying - 2 bits/symbol)
* **8-PSK** (8-Phase Shift Keying - 3 bits/symbol)
* **16-QAM** (16-Quadrature Amplitude Modulation - 4 bits/symbol)
* **64-QAM** (64-Quadrature Amplitude Modulation - 6 bits/symbol)
### 2. Channel Models
* **AWGN**: Additive White Gaussian Noise using Box-Muller transformations.
* **Rayleigh Fading**: Simulates flat-fading multipath channels with Rayleigh-distributed envelope gains.
* **Rician Fading**: Simulates line-of-sight multipath channels with a configurable Rician $K$-factor.
### 3. Visualizations
* **Interactive Constellation Diagram**: Shows received noisy symbols plotted against ideal decision points (magenta crosses) with zoom and pan controls.
* **BER vs. SNR Performance Curves**: A semi-log graph plotting real-time experimental bit error rates alongside theoretical performance curves.
* **Time-Domain Waveforms**: Real-time oscilloscope-style view of the filtered In-Phase ($I$) and Quadrature ($Q$) signals.
* **Eye Diagram**: Visualizes Inter-Symbol Interference (ISI) and noise margin by overlaying signal traces synchronized with the symbol duration.
* **Power Spectral Density (PSD)**: Displays the signal spectrum computed via a 1024-point Cooley-Tukey Radix-2 FFT with Hamming windowing.
### 4. Pulse Shaping Filters
* **Rectangular** (No filter)
* **Raised Cosine** (with adjustable roll-off $\alpha$)
* **Root Raised Cosine (RRC)** (with adjustable roll-off $\alpha$)
---
## 📈 Diagnostic Metrics (Real-Time)
The analyzer computes and displays:
* **Simulated Bits & Bit Errors**
* **Measured Bit Error Rate (BER)**
* **Theoretical Bit Error Rate (BER)**
* **RMS & Peak Error Vector Magnitude (EVM %)**
* **Eb/N0 (Energy per Bit to Noise Power Spectral Density Ratio)**
---
## 💻 Running Locally
Since this is a fully static client-side web application, you can run it without any compilation:
1. Clone or download this repository.
2. Double-click the `index.html` file to open it directly in your browser.
3. (Optional) Run a local HTTP server for optimal browser asset loading:
   * **Node.js**: `npx http-server`
   * **Python**: `python -m http.server 8000`
---
## 📚 Mathematical Formulations
### Theoretical BER under AWGN
* **BPSK / QPSK**:
  $$P_b = Q\left(\sqrt{2\frac{E_b}{N_0}}\right)$$
* **16-QAM**:
  $$P_b \approx \frac{3}{4} Q\left(\sqrt{\frac{SNR_{linear}}{5}}\right)$$
* **64-QAM**:
  $$P_b \approx \frac{7}{12} Q\left(\sqrt{\frac{SNR_{linear}}{21}}\right)$$
Where $Q(x) = \frac{1}{2}\text{erfc}\left(\frac{x}{\sqrt{2}}\right)$.
### Fading Channels
Theoretical BER curves for Rayleigh and Rician channels are computed via numerical integration of the AWGN error rate over the channel power gain distribution:
$$P_{b, fading} = \int_{0}^{\infty} P_{b, AWGN}(x \cdot SNR) f(x) \, dx$$
where $f(x)$ is the probability density function (PDF) of the channel gain
