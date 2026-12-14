# OTFS vs OFDM for UAV–LEO satellite links

MATLAB simulations from a TÜBİTAK 2242 university research project. The project compares OTFS (Orthogonal Time Frequency Space) and OFDM modulation on a high-mobility link between a UAV and a LEO satellite. The comparison covers bit error rate, physical-layer secrecy and resistance to jamming.

Authors: **Semih Ruşen Ünüvar** and **Şule Betül Budak**, Sakarya University, Electrical and Electronics Engineering. The code is shared with the consent of the project team.

## Scenario

| Parameter | Value |
|---|---|
| Carrier | 1.5 GHz (L-band) |
| Subcarrier spacing | 15 kHz |
| OTFS grid | M = 512 (delay) × N = 128 (Doppler) |
| Satellite | LEO, 600 km altitude, ~7.5 km/s |
| Elevation angles | 10°, 30°, 60° |
| UAV speed | 0, 150, 300 km/h |
| Modulation | QPSK, 16-QAM |
| Channel | 3GPP EVA delay profile with ITU-R P.618-14 rain attenuation and scintillation |
| Receiver | Message-passing (MP) detection in the delay-Doppler domain |
| Security | Wyner wiretap secrecy capacity (Bob / Eve) |
| Jamming | Barrage jammer, JSR 0–20 dB |

## Repository layout

```
channel/      LEO-UAV geometry, Doppler, EVA + ITU-R P.618 channel, non-GSO statistics
security/     Wyner wiretap model and barrage jammer model (+ sanity tests)
simulation/   OTFS end-to-end systems (QPSK, 16-QAM), jammer analysis, OFDM reference
prototypes/   Early week-1 geometry script and a small effective-matrix OTFS/OFDM prototype
results/      Saved .mat results (wiretap and jammer runs)
figures/      Result plots
```

| File | Purpose |
|---|---|
| `channel/leo_channel.m` | Slant range, free-space loss, rain and scintillation loss, Doppler and excess delay |
| `channel/eva_channel.m` | Combined EVA tap gains, delays and per-tap Doppler for the LEO-UAV link |
| `channel/nongso_istatistik.m` | ITU-R P.618-14 Section 8 long-term statistics for non-GSO paths |
| `security/wiretap_model.m` | Secrecy capacity `Cs = max(0, C_Bob − C_Eve)` |
| `security/barrage_jammer_model.m` | Wideband jammer noise for a given JSR, plus secrecy capacity under jamming |
| `simulation/otfs_system.m` | Final OTFS master script (LEO/EVA channel, target SINR, figures 1–3) |
| `simulation/otfs_jammer_analysis.m` | OTFS with MP receiver, wiretap and jammer integration |
| `simulation/otfs_system_qpsk.m`, `otfs_system_16qam.m` | End-to-end OTFS chains per modulation |
| `simulation/ofdm_system.m` | OFDM reference chain with the same channel, wiretap and jammer models |

## Running

MATLAB. The OFDM reference and the prototypes also use Communications Toolbox functions such as `qammod` and `biterr`. Add all folders to the path and run a script from `simulation/`:

```matlab
addpath(genpath(pwd));
run('simulation/otfs_system.m');
```

Comments in the code are in Turkish.

## Figures

| | |
|---|---|
| ![](figures/01_otfs_qpsk_ber_leo.jpg) | ![](figures/02_otfs_16qam_ber_leo.jpg) |
| ![](figures/05_otfs_secrecy_capacity.jpg) | ![](figures/06_jsr_ber_qpsk_300kmh.jpg) |

All plots are in [`figures/`](figures).

## References

- R. Hadani et al., "Orthogonal Time Frequency Space Modulation," IEEE WCNC, 2017.
- A. D. Wyner, "The Wire-Tap Channel," Bell System Technical Journal, 1975.
- ITU-R P.618-14, Propagation data and prediction methods required for the design of Earth-space telecommunication systems.
- 3GPP TS 36.101, Extended Vehicular A (EVA) channel model.
