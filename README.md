# Biomedical Signal Processing and Systems Analysis

Three MATLAB numerical analysis projects developed for BME532 Signals and Systems at Toronto Metropolitan University (Fall 2026). They explore continuous-time LTI models, Fourier series, and discrete-frequency analysis of biomedical signals.

## Project overview

| Project | Concepts and implementation |
| --- | --- |
| [LTI system analysis](lab2-system-analysis/BME532_Lab2.m) | Characteristic roots of an RC op-amp model, impulse responses, numerical convolution, analytical comparison, superposition and BIBO stability |
| [Fourier series](lab3-fourier-series/BME532_Lab3.m) | Complex Fourier coefficients, magnitude/phase spectra, reconstruction at N = 5, 20, 50 and 500, time shifts and DC removal |
| [FFT and ECG modulation](lab4-fft-ecg/BME532_Lab4.m) | FFT/IFFT, pulse width and spectral behavior, modulation, ECG-like signal analysis, 700 Hz carrier and demodulation before filtering |

## Run locally

Use MATLAB R2020a or later (including Signal Processing Toolbox for the square and sinc functions). Open each script from its own directory and run it. Figures are saved in dedicated output directories. Lab 2 intentionally pauses between selected graphical convolution frames when run in desktop MATLAB.

### Lab 4 data

The original course-provided ECG dataset is **not included**. The public script automatically creates a synthetic ECG-like periodic pulse train of 30,000 samples at 4 kHz. It has a known fundamental frequency of 11/7.5 ≈ 1.467 Hz, so the FFT peak calculation can be demonstrated without redistributing the original data. This is a mathematical example, not a patient recording or diagnostic tool.

If you separately have a permitted local copy of the course dataset, place `lab1D_variables.mat` next to the Lab 4 script. Required variables are `mhb` (waveform), `t` (time vector), and `ts` (sample interval). The repository ignores all MAT files.

## Demonstration results

The following plots are independently generated illustrations of the corresponding calculations (not exported MATLAB screenshots).

![Fourier reconstruction and FFT modulation illustration](docs/signal-analysis-preview.png)

- The op-amp characteristic polynomial with the specified 10 kΩ resistors and 1 μF capacitors yields poles of approximately −261.80 and −38.20 s⁻¹.
- Fourier reconstruction uses increasingly many harmonics to approximate periodic signals.
- With the synthetic 4 kHz sample stream, the FFT frequency grid is spaced by 0.1333 Hz. The dominant component within 1–2 Hz occurs at 1.4667 Hz, as designed.
- Multiplication by a 700 Hz cosine shifts spectral energy around positive and negative carrier frequencies. A second multiplication produces baseband and high-frequency components prior to filtering.

## Portfolio adaptation and verification

The original lab calculations were preserved, with a standalone characteristic-root helper replacing the course textbook helper files and a reproducible synthetic input added for the ECG exercise. The filename mismatch was corrected and single-period selection now uses the estimated period. Numerical reference calculations were independently checked with NumPy; MATLAB was not available for an end-to-end execution of the scripts. This is educational work, not a clinically validated biomedical signal processor.
