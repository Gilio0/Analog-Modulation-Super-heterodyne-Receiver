# Analog Modulation and Superheterodyne Receiver

## Project Overview

This MATLAB project simulates a multi-channel AM communication system and a superheterodyne-style receiver. It combines five audio signals using **DSB-SC amplitude modulation**, frequency-division multiplexing (FDM), channel selection, intermediate-frequency (IF) conversion, and baseband demodulation.

The receiver processes each channel separately and reconstructs the original audio signals.

## System Description

Five audio sources are assigned distinct carrier frequencies:

| Audio channel | Carrier frequency |
|---|---:|
| BBC Arabic 2 | 100 kHz |
| FM 9090 | 155 kHz |
| Quran Palestine | 210 kHz |
| Russian Voice | 265 kHz |
| Sky News Arabia | 320 kHz |

### Transmitter

1. **Audio input:** Reads five WAV audio files and combines stereo channels into mono signals.
2. **Sampling-rate increase:** Upsamples each message by a factor of 15 using interpolation.
3. **Signal spectrum analysis:** Computes and plots the FFT magnitude spectra of the input messages.
4. **DSB-SC modulation:** Modulates each message onto its assigned carrier using MATLAB's `ammod` function.
5. **FDM signal generation:** Adds the five modulated signals to form a composite signal containing all five channels.

### Receiver

1. **RF channel selection:** Designs and applies band-pass filters to separate the individual modulated channels from the composite FDM signal. A high-pass filter is used for the highest-frequency channel.
2. **IF conversion:** Mixes each selected channel with a local oscillator to translate it to an intermediate frequency of **27.5 kHz**.
3. **IF filtering:** Applies equiripple band-pass filters to select the desired IF components.
4. **Baseband conversion:** Mixes each IF signal with a 27.5 kHz oscillator to recover its baseband content.
5. **Low-pass filtering:** Removes unwanted high-frequency mixing components using equiripple low-pass filters.
6. **Audio reconstruction:** Downsamples the recovered signals by 15 and writes the demodulated outputs as WAV files.

## Repository Contents

| File | Description |
|---|---|
| `Modulation.m` | MATLAB implementation of the five-channel modulation, multiplexing, receiver filtering, IF conversion, and audio recovery process. |
| `Project requirements.pdf` | Project specification and requirements. |
| `Report.pdf` | Project report. |

## How to Run

1. Clone or download this repository.
2. Open `Modulation.m` in MATLAB.
3. Update the five WAV input paths near the beginning of the script to point to audio files available on your computer.
4. Ensure the input files are stereo WAV files with a compatible sampling rate and contain the expected audio channels.
5. Run the script.

The script generates frequency-spectrum plots at different receiver stages and writes the recovered audio files:

- `Demodulated_BBCArabic2.wav`
- `Demodulated_FM9090.wav`
- `Demodulated_QuranPalestin.wav`
- `Demodulated_RussianVoice.wav`
- `Demodulated_SkyNewsArabia.wav`

## Software Requirements

- MATLAB
- Communications Toolbox (for `ammod`)
- Signal Processing Toolbox (for functions such as `audioread`, `audiowrite`, `interp`, and filter design)

Some filter-design functions used in the script, including `fdesign` and `design`, may depend on the MATLAB toolbox version.

## Notes

- The original audio WAV files are not included in this repository. You must provide your own compatible input files and update the paths in the script.
- The script uses hard-coded input file paths that must be changed before running it on another computer.
- The project is a MATLAB simulation; it does not represent a physical RF hardware implementation.
- The generated figures are used to inspect the signal spectra during modulation, channel selection, IF processing, and baseband recovery.

## Author

**Amr Metwally**
