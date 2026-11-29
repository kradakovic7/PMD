# PMD of erbium-doped fiber: Fixed Analyzer and Sagnac measurements

*A student's guide for telecommunications engineers.* What was measured, how, with which equipment and scripts, what came out, and what it means for a link.

Status: November 2026. FA campaign: January–June 2026. Sagnac campaign: 17–18 November 2026.
All paths are relative to `PMD/OSA_automatization/`.

---

## 1. Results at a glance

**Fibers:** erbium-doped fiber (EDF), 10 m, 20 m and 30 m pieces, the kind used inside EDFA amplifiers.

**Quantity measured:** first-order PMD, i.e. the differential group delay (DGD) Δτ between the two principal states of polarization (PSPs).

| Fiber | FA, O-band (1240–1395 nm) | FA, L-band (≈1550–1725 nm) | FA, L-band, K = 1 | Sagnac, 1610–1685 nm |
|---|---|---|---|---|
| 10 m | 0.175 ± 0.024 ps | 0.264 ± 0.030 ps | 0.322 ps | **0.353 ps** |
| 20 m | 0.297 ± 0.041 ps | 0.481 ± 0.068 ps | 0.586 ps | **0.724 ps** |
| 30 m | 0.541 ± 0.016 ps | 0.820 ± 0.045 ps | 1.000 ps | **1.088 ps** |

- FA values: mean ± standard deviation over 100 random input polarization states, with the mode-coupling factor K = 0.82.
- "K = 1" column: the same L-band FA results without the mode-coupling factor (÷ 0.82), explained in §6.
- Sagnac values: sine-fit estimate, mean of 5 sweeps; the sweeps agree to within 0.0002 ps.

**Main conclusions:**
1. **DGD grows linearly with length** in both methods. These EDF pieces are in the weak (no) mode-coupling regime: they behave like one birefringent element, not like a long telecom fiber with random coupling.
2. **K should therefore be 1, not 0.82.** With K = 1, FA and Sagnac agree to within 8–9 % for 10 m and 30 m. The 20 m fiber is the outlier in both methods.
3. **Sagnac gives 0.0367 ps per metre of EDF** (36.7 ps/km, linear), with an intercept of −0.013 ps, i.e. the test loop itself adds almost nothing.
4. **For a weakly coupled fiber, ps/√km is the wrong unit.** Quote DGD per length (ps/m or ps/km) or the group birefringence (≈ 1.1·10⁻⁵).
5. **Second-order PMD (PCD):** FA gives values; the Sagnac setup used here cannot measure it reliably (§7).

---

## 2. Background for the telecom reader

### 2.1 PMD, DGD and PSPs
A single-mode fiber carries two orthogonal polarization modes. If the fiber is birefringent (core not perfectly round, stress, bending), the two modes travel at slightly different group velocities. A pulse launched in a mixed polarization arrives as two copies separated in time by the **DGD, Δτ**. The two input polarizations that arrive undistorted (to first order) are the **principal states of polarization (PSPs)**.

- **First-order PMD:** the DGD itself, in ps.
- **Second-order PMD (SOPMD):** how the DGD and the PSPs change with frequency, in ps². Its component parallel to the PMD vector is the **polarization-dependent chromatic dispersion (PCD)**, dΔτ/dω: each polarization effectively sees slightly different chromatic dispersion.

### 2.2 Two coupling regimes: why it matters for the formulas
- **Weak (no) coupling, short or highly birefringent fiber:** the fast and slow axes stay the same along the fiber. DGD is deterministic and grows **linearly** with length: Δτ = L·Δn_g / c.
- **Strong (random) coupling, long telecom links:** the axes change randomly along the fiber. DGD becomes a random variable (Maxwellian) whose mean grows with **√L**. That is why the PMD coefficient of link fiber is specified in ps/√km.

Standard measurement formulas contain a **mode-coupling factor K**:
- K = 0.82 for strong coupling (ITU-T G.650.2; some scripts here use 0.805, the Poole–Favin value);
- K = 1 for no coupling.

Using the strong-coupling value on a weakly coupled sample underestimates the DGD by 18 %.

### 2.3 Standards
- **IEC 60793-1-48 / ITU-T G.650.2:** PMD test methods. The **Fixed Analyzer (FA)** method, also called wavelength scanning, is Method A in IEC 60793-1-48.
- **The Sagnac interferometer** is not a standard method for fiber PMD. It is used here as an independent laboratory check (Olson et al. 1998; Golub & Simova 2002).

### 2.4 Why EDF?
Every EDFA contains 5–30 m of EDF. Its PMD adds to the link's PMD at every amplifier site. EDF is a special fiber: a small, highly doped core, and it is often coiled tightly. So its PMD per metre can be much larger than that of transmission fiber.

---

## 3. Samples and equipment

| Item | Model / description |
|---|---|
| Fibers under test | EDF, 10 m, 20 m, 30 m (same pieces in both methods) |
| Broadband source | OBS-15A (ASE source, covers O to L band) |
| Polarizer | OVP-15 in-line fiber polarizer |
| Optical spectrum analyzer | ANDO/Yokogawa AQ6317, GPIB address 5 |
| GPIB–PC link (FA) | Prologix GPIB-USB (serial, `/dev/ttyUSB0`) |
| GPIB–PC link (Sagnac) | UsbGpib-type adapter (USBTMC, USB ID 03eb:2065) |
| Polarization control (FA) | 3-paddle controller driven by stepper motors via an Arduino (`/dev/ttyACM0`) |
| Coupler (Sagnac) | 2×2 fused coupler, 1310/1550 nm, 50/50, ~3.5 dB |
| PC | Linux under WSL2 (Windows), Python 3 (system interpreter), pyvisa + pyvisa-py |

---

## 4. Method 1: Fixed Analyzer (FA)

### 4.1 Principle in one paragraph
Polarized broadband light passes through the fiber and then through a polarizer used as an analyzer. Because the fiber's polarization rotation depends on wavelength, the transmitted power oscillates with wavelength: maxima where the output polarization lines up with the analyzer, minima where it is crossed. The more DGD, the faster the oscillation. **Counting extrema** across a wavelength window gives the DGD:

    Δτ = K · N_e · λ1 · λ2 / ( 2 · c · (λ2 − λ1) )

- N_e: number of extrema (maxima + minima) in the window λ1 … λ2;
- K: the mode-coupling factor (§2.2).

Because the extrema count depends on the input polarization, the measurement is repeated for many random input states and averaged.

### 4.2 Setup
The standard FA chain (IEC 60793-1-48): source → polarizer → polarization controller → fiber under test → analyzer (polarizer) → OSA.

In our implementation the polarization state is set by a motorized 3-paddle controller. Before every sweep each paddle is turned to a random angle between 1° and 90°.

The **reference spectrum** is recorded without the fiber under test and without the polarizer (wording from the processing script). It contains the source spectrum and the losses of the rest of the chain.

> Note for the reader: the exact order of components on the bench is not recorded in the code. Check it against the lab notebook before quoting it.

### 4.3 Acquisition
Script: `OSA_polarizer_works_trace_A_only.py`.

1. Connect to the Arduino and to the OSA (via Prologix). Verify with `*IDN?`.
2. Set the OSA span (1230–1730 nm in the latest version of the script; earlier campaigns used band-specific spans, e.g. 1200–1425 nm and 1550–1725 nm).
3. Repeat 100 times:
   1. set a random polarization;
   2. wait 2 s;
   3. single sweep (`SGL`), then a fixed wait of 60 s;
   4. read the wavelengths (`WDATA`) and the levels (`LDATA`);
   5. save `<n>.csv`.

Raw data folders:
- O-band: `PMD_Spectra_10m`, `PMD_Spectra_20m`, `PMD_Spectra_30m`, … (1200–1425 nm);
- L-band: `PMD_Spectra_10m_1550nm`, … (1550–1725 nm, 1751 points);
- references: `PMD_Spectra_*_reference`.

### 4.4 Processing step 1: difference spectrum
Script: `diff_reference_and_measurement_results.py`.

- For each of the 100 files: **Difference (dB) = Measurement (dBm) − Reference (dBm)**. The reference is a single file, e.g. `PMD_Spectra_1550nm_reference/3.csv`.
- Points are matched by wavelength (nearest within 0.05 nm). Points below a cut-off wavelength are dropped (to remove start-of-scan artefacts).
- Output: `DIFF_results_final/PMD_Differences_<L>[_1550nm]/<n>_diff.csv`, with columns Wavelength; Meas; Ref; Diff.

### 4.5 Processing step 2: DGD, PCD and cross-band prediction
Final script: `pmd_sompd_prediction_absorption_all_testing_22_6_2026.py` (one pipeline for everything).

For each of the 100 difference spectra:

1. **Window:** O-band 1240–1395 nm. The L-band windows end at 1725 nm and are centred at 1640 / 1645 / 1657.5 nm for 10 / 20 / 30 m.
2. **Smoothing:** Savitzky–Golay filter on the dB difference (window 21 points, 3rd order).
3. **Extrema detection:** Billauer peak/valley detector on the smoothed dB trace. The detection threshold Δ is chosen automatically by the **stable-plateau method**:
   - scan Δ from 0.1 to 3.0 dB (200 steps);
   - count the extrema at each Δ;
   - take the first Δ range where the count stays constant over at least 0.3 dB;
   - use the middle of that range.

   This avoids hand-tuning the threshold for each file.
4. **Global DGD:** the formula in §4.1, with K = 0.82 and the window edges as λ1, λ2.
5. **PMD coefficient:** DGD / √L (ps/√km). See §8 for why this is questionable here.
6. **Local DGD** between neighbouring extrema: Δτ_local = π / |ω_{n+1} − ω_n|.
7. **PCD:** finite differences of the local DGD, PCD_i = Δ(Δτ_local) / Δω̄, and the **PCD_rms** = √(mean PCD_i²) per file.
8. **Cross-band prediction** (O-band runs only):
   - split the window into sub-bands of about 7 extrema each;
   - remove each sub-band's slow envelope (5th-order polynomial);
   - count the extrema per sub-band to get DGD(ω);
   - take the mean slope dΔτ/dω over the sub-bands with at least 5 extrema;
   - extrapolate to a target wavelength by first-order Taylor: Δτ(ω₂) ≈ Δτ(ω₁) + (dΔτ/dω)·(ω₂ − ω₁).

   Targets: the L-band window centre (to validate against the L-band measurement) and 1490 nm (inside the Er absorption band, where FA cannot measure because the EDF absorbs the light).

Output per run: `SOPMD_SUMMARY.csv` (one row per file) plus a diagnostic PNG per file. Final runs: `FINAL_RESULTS_MAG/<L>[_1550nm]/` and `FINAL_RESULTS_MAG_222_6_2026_v2/<L>_Oband_pred/`.

### 4.6 FA results

| Fiber | O-band DGD | L-band DGD | O-band PCD_rms (median) | L-band PCD_rms (median) |
|---|---|---|---|---|
| 10 m | 0.175 ± 0.024 ps | 0.264 ± 0.030 ps | 0.0032 ps² | 0.0176 ps² |
| 20 m | 0.297 ± 0.041 ps (99 files) | 0.481 ± 0.068 ps | 0.0152 ps² | 0.0858 ps² |
| 30 m | 0.541 ± 0.016 ps | 0.820 ± 0.045 ps | 0.0144 ps² | 0.1461 ps² |

All with K = 0.82, mean ± std over 100 polarization states.

**Cross-band prediction from the O-band** (`FINAL_RESULTS_MAG_222_6_2026_v2`):

| Fiber | Predicted at L-band centre | Measured in L-band | Predicted at 1490 nm |
|---|---|---|---|
| 10 m | 0.246 ± 0.100 ps (1640 nm) | 0.264 ps | 0.217 ± 0.066 ps |
| 20 m | 0.642 ± 0.202 ps (1645 nm) | 0.481 ps | 0.498 ± 0.125 ps |
| 30 m | 0.949 ± 0.162 ps (1657.5 nm) | 0.820 ps | 0.771 ± 0.095 ps |

> The thesis figure script `fig_crossband_prediction.py` contains slightly different hard-coded numbers: O-band 0.172 / 0.275 / 0.519 ps, prediction 0.277 / 0.519 / 0.801 ps, measurement 0.265 / 0.482 / 0.826 ps. They come from an earlier estimator variant. The tables above are taken from the summary files on disk.

**Earlier campaign (O-band, 10–50 m),** `PMD_summaries/FINAL_TREND_DATA.csv`, PMD coefficient in ps/√km: 10 m 1.75, 20 m 2.13, 30 m 3.11, 40 m 3.28, 50 m 2.37. 60 m was excluded because of signal artefacts.

The coefficient grows with length instead of staying constant. That is the first hint that ps/√km (strong coupling) is not the right model for these samples.

---

## 5. Method 2: Sagnac loop (independent check)

### 5.1 Principle in one paragraph
- The fiber under test and a polarizer are placed in a loop closed by a 2×2 coupler.
- Light from the source is split into two beams that travel the loop in opposite directions and recombine in the coupler.
- Both beams pass through the same fiber, so ordinary path-length changes cancel. What remains is the polarization difference created by the fiber's birefringence.
- The output port shows a fringe pattern whose spacing directly gives the DGD:

      fringe period Λ = λ² / (c · Δτ)

- **No coupling factor K appears.** For a weakly coupled fiber this is a direct measurement.

### 5.2 Setup
```
OBS-15A ──► coupler A (100 %)          coupler C ──► OVP-15 ──┐
                       [2×2 coupler]                         │ loop
OSA ◄────── coupler B                  coupler D ──► EDF ────┘
```
- No polarization controller; the fiber ends are not rotated.
- **Single-mode** patch cord from port B to the OSA. A multimode cord was used on the first day; it made no difference to the DGD.
- Everything in the loop is taped down.
- Reference document: `SAGNAC_method/EDF_Sagnac_Loop_Setup.pdf`.

**Reference ("step 0"):** the loop is opened, the source stays on port A, and the OSA records port C, then port D. The reference is **R(λ) = P_C + P_D**: the light entering the loop. It also gives the coupler split ratio κ = P_D / (P_C + P_D):

| λ (nm) | 1570 | 1590 | 1610 | 1630 | 1650 | 1670 | 1690 | 1715 |
|---|---|---|---|---|---|---|---|---|
| κ | 0.522 | 0.499 | 0.483 | 0.466 | 0.455 | 0.444 | 0.426 | 0.404 |

The coupler is a 1310/1550 nm part, so its split drifts to 40:60 at the long-wavelength end. That only slightly reduces fringe contrast and does not move the fringes.

### 5.3 Acquisition
Script: `SAGNAC_method/OSA_zajem.py`.

```
python3 OSA_zajem.py --check
python3 OSA_zajem.py --out Sagnac_30m_18_11_2026 --start 1600 --stop 1715 \
    --res 1.0 --points 1001 --n 5 --quick-look --note "Sagnac, 30 m EDF"
```

Settings used:

| Setting | Value |
|---|---|
| Resolution bandwidth | 1.0 nm |
| Points | 1001 |
| Sweeps per fiber | 5 |
| Sweep time | ≈ 18 s |
| Span | 10 m: 1570–1715 nm; 20 m: 1590–1715 nm; 30 m: 1600–1715 nm; step 0: 1570–1715 nm |

What the script adds compared with the FA acquisition:
- **Settings check:** all settings are read back from the OSA; a mismatch stops the run before any data is taken.
- **Sweep end:** detected by polling `SWEEP?` instead of a fixed 60 s wait.
- **Trace checks:** each trace is checked for completeness (point count, uniform wavelength step, correct range) and re-read if needed.
- **No overwriting:** existing files are never overwritten, so an interrupted run continues where it stopped.
- **Log:** every run writes a log (`acquisition_log.jsonl`) with settings, sweep times and a free-text note.

Why these settings:
- **1.0 nm resolution:** at 0.2 nm the long-wavelength end fell below the OSA's sensitivity. 1.0 nm still resolves fringes 9–25 nm apart and gave the same DGD as 0.5 nm.
- **5 sweeps:** they agree to within 0.01 dB, so more are not needed.

### 5.4 Processing
Script: `SAGNAC_method/normalize_reference.py`.

```
python3 normalize_reference.py --ref Step0_portC_18_11_2026 Step0_portD_18_11_2026 \
    --meas Sagnac_30m_18_11_2026 --out Normalized_30m_... --wl-min 1610 --wl-max 1685 --detrend 3
```

1. **Normalize:** T(λ) [dB] = measured − reference, the reference being port C + port D averaged and added in linear power. This removes the source spectrum, which falls by more than 35 dB across the band.
2. **Analysis window: 1610–1685 nm.**
   - Above about 1685 nm the loop output reaches the OSA noise floor (about −62 dBm) and the extrema become noise.
   - Below about 1610 nm the EDF's absorption tail adds a steep slope.
3. **Remove the remaining slow trend** with a 3rd-order polynomial.
4. **Three DGD estimates:**
   - **extrema:** DGD from neighbouring extrema of the same kind;
   - **Fourier:** the peak of the spectrum of the fringe pattern;
   - **sine fit (main result):** a sinusoid fitted over optical frequency, using every point. It is the most stable estimate and works even with only 3 fringes (10 m). Tested on synthetic data with a known answer.

Output: a normalized CSV and a plot per sweep, plus `summary.csv`.

### 5.5 Sagnac results

| Fiber | Sine fit | Fourier | Extrema | Fringe depth |
|---|---|---|---|---|
| 10 m | 0.3533 ps | 0.347 ps | 0.361 ± 0.011 ps | 10.9 dB |
| 20 m | 0.724 ps | 0.694 ps | 0.735 ± 0.060 ps | 9.0 dB |
| 30 m | 1.0881 ps | 1.086 ps | 1.089 ± 0.025 ps | 5.1 dB |

Folders: `SAGNAC_method/Normalized_{10,20,30}m_step0_1610_1685_18_11_2026/`.

- **Linear fit of DGD against length:** 0.0367 ps/m, intercept −0.013 ps. The 20 m point is 0.002 ps off the line.
- **The 20 m fiber shows irregular fringe spacing.** Its realistic uncertainty is about ±0.02–0.03 ps. For 10 m and 30 m the three estimators agree to within 0.01 ps.
- **The fit's own error (±0.002 ps) is optimistic.** Realistic uncertainty comes from comparing estimators and analysis windows (about ±1–2 %).

---

## 6. Comparing the two methods

| Fiber | FA L-band (K = 0.82) | FA L-band (K = 1) | Sagnac | Sagnac / FA (K = 1) |
|---|---|---|---|---|
| 10 m | 0.264 ps | 0.322 ps | 0.353 ps | 1.10 |
| 20 m | 0.481 ps | 0.586 ps | 0.724 ps | 1.24 |
| 30 m | 0.820 ps | 1.000 ps | 1.088 ps | 1.09 |

**Interpretation:**
- **Both methods show DGD ∝ L** (FA L-band 1 : 1.82 : 3.10; Sagnac 1 : 2.05 : 3.08). That is the signature of weak coupling, so K = 1 is the right choice for these samples.
- **With K = 1, the methods agree to within 8–10 % for 10 m and 30 m.** Possible reasons for the remaining gap:
  - different wavelength windows (FA about 1550–1725 nm, Sagnac 1610–1685 nm);
  - different estimators (extrema count over the full window vs sine fit);
  - extrema counting underestimates when the window edges cut fringes;
  - the fiber may lie differently on the two setups (bending changes the birefringence of short fibers).
- **20 m is the outlier in both methods** (FA below the linear trend; Sagnac with irregular fringes). That points to a property of that fiber piece, e.g. a twist or local axis rotation, not to a method error.
- **What agreement proves, and what it doesn't:** both methods read DGD from spectral fringe spacing with the same OSA on the same fiber. Agreement confirms FA's processing and the K choice, but not common-mode errors such as OSA wavelength calibration. A fully independent check would need a time-domain or Jones-matrix (JME) instrument.

**Recommended next step:** re-run the FA L-band analysis with K = 1, in the same 1610–1685 nm window and with the same sine-fit estimator. Then the two methods differ only in hardware.

---

## 7. Second-order PMD (PCD)

**FA** gives a PCD_rms per polarization state (§4.6). Caution: PCD_rms is computed from finite differences of local DGDs, and each local DGD comes from two extrema positions. Small errors in those positions are amplified by the double differencing, so PCD_rms partly reflects measurement scatter, not only fiber physics. The signed sub-band slope used for the cross-band prediction is a better-defined quantity.

**Sagnac:** script `SAGNAC_method/pcd_sagnac.py`.
- **Method:** a "chirped" sine fit, in which the DGD changes linearly with frequency. The slow background is fitted together with the fringes.
- **Validation:** on synthetic data it recovers a known slope to within 1 %.
- **On the measured spectra the result is not usable:** the slope changes sign between fibers (+2.2, −2.9, +0.06 ·10⁻³ ps²) and changes strongly with the analysis window, although the 5 sweeps agree with each other.
- **Interpretation:** a systematic effect of this loop configuration is larger than the real PCD. A polarizer in the loop makes the fringes depend on the axis angle and on the patch-cord birefringence; both slightly distort the local fringe spacing. Golub & Simova (2002) state the same limitation and propose a "π-shifted" Sagnac (half-wave plate plus polarization controller, no polarizer) that recovers the phase directly and allows second-order PMD to be measured.

**Conclusion:** use FA for PCD. Use the Sagnac loop only for first-order DGD.

---

## 8. What the numbers mean for a link

- **Per amplifier:** an EDFA with 10–30 m of this EDF contributes about 0.35–1.1 ps of DGD, i.e. about 37 ps/km of EDF. That is very high compared with transmission fiber (G.652.D: PMD_Q ≤ 0.20 ps/√km, about 0.2 ps for 1 km). It is still small in absolute terms, because the fiber is short.
- **In a cascade:** the EDF axes in different amplifiers are randomly oriented, so their DGD vectors add like a random walk, growing with √N. For 100 amplifiers with about 1 ps each that is roughly 10 ps, which is relevant for 10 Gb/s NRZ (rule of thumb: mean DGD ≤ 10 % of the bit period, i.e. about 10 ps) and significant for 40 Gb/s direct detection. Coherent 100G+ receivers compensate this in DSP.
- **Correct unit:** a datasheet value in ps/√km for such a short, weakly coupled fiber would be misleading. Quote ps/m (or ps/km) and the length, or the group birefringence Δn_g ≈ 1.1·10⁻⁵.

---

## 9. Lessons learned (practical)

### Spectral settings
- **Fringe spacing vs resolution:** keep the fringe period at least a few times the OSA resolution. At about 1 ps the period near 1650 nm is about 9 nm, so 1 nm resolution is fine.
- **Sensitivity:** at fine resolution (0.2 nm) less light falls into each bin. The weak long-wavelength end then drops below the OSA's sensitivity (it reports −210 dBm). Either use a coarser resolution or a higher sensitivity setting (slower sweep).
- **Window choice:** don't analyse where the signal is on the noise floor; there the noise creates fake extrema.

### References
- **FA:** the reference must be recorded with the same OSA settings as the measurement.
- **Sagnac:** a loop with a short fiber in place of the EDF is *not* a good reference. With only the polarizer in the loop the output should be dark, but residual birefringence of the patch cords lets light through. The level then depends on how the cords happen to lie (two such references differed by 9 dB). Step 0 (ports C + D) is the right reference.
- **Timing:** take the reference close in time to the measurement; the source level drifted about 0.4 dB in a few minutes.

### Instrument control
- **Adapters:** the Prologix adapter (FA) and the UsbGpib adapter (Sagnac) need different software. The UsbGpib adapter has quirks:
  - no device clear;
  - a read timeout locks it up;
  - after an interrupted run the replies are shifted by one.

  Recovery: replug the adapter and re-attach it to WSL (`usbipd attach --wsl --busid 2-9`).
- **Multimode vs single-mode cord to the OSA:** no effect on the DGD, as long as the cord doesn't move between reference and measurement.

---

## 10. How to reproduce

**FA:**
1. Record the reference, then 100 polarization states per fiber (`OSA_polarizer_works_trace_A_only.py`; set `OUTPUT_DIR` and the span).
2. Compute the difference spectra (`diff_reference_and_measurement_results.py`; set `REFERENCE_FILE`, `INPUT_FOLDER`, `OUTPUT_FOLDER`).
3. Run `pmd_sompd_prediction_absorption_all_testing_22_6_2026.py` with `MEASUREMENT_FOLDER`, `FIBER_LENGTH_KM`, the window, and `K` (consider K = 1, §6).

**Sagnac** (in `SAGNAC_method/`, using system `python3`):
1. Attach the GPIB adapter to WSL, then run `python3 OSA_zajem.py --check`.
2. Build the loop with the EDF, tape everything down, and take 5 sweeps (command in §5.3).
3. Repeat for each fiber length.
4. Open the loop and record step 0: port C, then port D, 3 sweeps each, over the widest span used.
5. Run `normalize_reference.py` with both step 0 folders as `--ref`, window 1610–1685 nm, `--detrend 3`.
6. Optional: `pcd_sagnac.py` (§7, for information only).

---

## 11. File map

| What | Where |
|---|---|
| FA raw spectra | `PMD_Spectra_<L>[_1550nm]/`, references `PMD_Spectra_*_reference/` |
| FA difference spectra | `DIFF_results_final/PMD_Differences_<L>[_1550nm]/` |
| FA final results | `FINAL_RESULTS_MAG/`, `FINAL_RESULTS_MAG_222_6_2026_v2/` |
| FA earlier trend (10–50 m) | `PMD_summaries/FINAL_TREND_DATA.csv` |
| Sagnac scripts | `SAGNAC_method/OSA_zajem.py`, `normalize_reference.py`, `pcd_sagnac.py` |
| Sagnac raw data | `SAGNAC_method/Sagnac_{10,20,30}m_18_11_2026/`, `Step0_port{C,D}_18_11_2026/` |
| Sagnac results | `SAGNAC_method/Normalized_*_step0_1610_1685_18_11_2026/` |
| Sagnac first-day tests | `SAGNAC_method/test_sweep_1..4`, `Reference_patchcord`, `Reference_shortfiber_2`, `Normalized_test*` |
| Sagnac setup notes | `SAGNAC_method/notes_setup.md`, `EDF_Sagnac_Loop_Setup.pdf` |

---

## 12. References

1. C. D. Poole, D. L. Favin, "Polarization-mode dispersion measurements based on transmission spectra through a polarizer," *J. Lightwave Technol.* 12(6), 917–929, 1994.
2. ITU-T G.650.2, *Definitions and test methods for statistical and non-linear related attributes of single-mode fibre and cable*.
3. IEC 60793-1-48, *Optical fibres – Measurement methods – Polarization mode dispersion*.
4. B. Olson, M. Karlsson, P. Andrekson, *IEEE Photon. Technol. Lett.* 10, 997, 1998 (Sagnac PMD method).
5. I. Golub, E. Simova, "π-shifted Sagnac interferometer for characterization of femtosecond first- and second-order PMD," *Opt. Lett.* 27(19), 1681–1683, 2002.
6. J. P. Gordon, H. Kogelnik, "PMD fundamentals," *PNAS* 97(9), 4541–4550, 2000.
