# Birefringence and PMD of erbium-doped fiber: Fixed Analyzer and Sagnac interferometry

*A student's guide for optics engineers.* The physics behind both methods, the signal models, how the spectra were processed, how each estimator was tested, the error sources, and the results.

Status: November 2026. FA campaign: January–June 2026. Sagnac campaign: 17–18 November 2026.
All paths are relative to `PMD/OSA_automatization/`.

---

## 1. Summary

**Samples:** erbium-doped fiber (EDF) pieces of 10, 20 and 30 m.

**Goal:** their differential group delay (DGD), Δτ, and if possible its frequency derivative.

**Methods:**
- **Fixed Analyzer (FA):** wavelength scanning between polarizers, 100 random input polarization states, extrema counting.
- **Sagnac loop with an in-loop polarizer:** broadband source and OSA, fringe-period estimation.

| Fiber | FA, O-band (K = 0.82) | FA, L-band (K = 0.82) | FA, L-band (K = 1) | Sagnac, 1610–1685 nm |
|---|---|---|---|---|
| 10 m | 0.175 ± 0.024 ps | 0.264 ± 0.030 ps | 0.322 ps | 0.3533 ps |
| 20 m | 0.297 ± 0.041 ps | 0.481 ± 0.068 ps | 0.586 ps | 0.724 ps |
| 30 m | 0.541 ± 0.016 ps | 0.820 ± 0.045 ps | 1.000 ps | 1.0881 ps |

**Key physical results:**
- **Δτ ∝ L in both methods:** a weakly coupled, essentially uniform linear retarder.
- **Sagnac slope:** dΔτ/dL = 0.0367 ps/m, which gives a group birefringence **Δn_g = c·dΔτ/dL ≈ 1.10·10⁻⁵**. The intercept (−0.013 ps) shows that the loop's own retardance contributes almost no group delay.
- **K should be 1:** the strong-coupling factor K = 0.82 used in the FA pipeline is not appropriate for these samples. With K = 1, FA and Sagnac agree to within 8–10 % for 10 m and 30 m. The 20 m piece deviates in both methods.
- **No reliable PCD from this Sagnac configuration:** the in-loop polarizer couples the axis angle and the lead retardance into the fringe positions at a level above the true PCD (§7).

---

## 2. Physics

### 2.1 Birefringence, phase retardance and DGD
A fiber with linear birefringence has fast and slow eigenaxes with effective indices n_f and n_s. Over a length L the phase retardance is

    φ(ω) = (ω/c) · Δn(ω) · L

and the differential group delay is its frequency derivative:

    Δτ = dφ/dω = (L/c) · (Δn + ω dΔn/dω) = L · Δn_g / c

So two quantities must be kept apart:
- **The retardance φ** is enormous (many 2π) and sensitive to temperature and bending. It sets *where* the fringes are.
- **Its slope, the DGD,** sets *how often* they repeat: the fringe period in optical frequency is Δν = 1/Δτ, or in wavelength Λ = λ²/(c·Δτ).

**Second order:** Δτ itself varies with ω. The parallel component dΔτ/dω (ps²) is the polarization-dependent chromatic dispersion (PCD). It equals the curvature of φ(ω); for a uniform retarder it comes from the dispersion of the birefringence.

### 2.2 Coupling regimes
- **No coupling:** the eigenaxes are fixed along the fiber, so the fiber is a single linear retarder and Δτ = L·Δn_g/c, linear in L.
- **Strong random coupling** (L ≫ coupling length h): Δτ is Maxwellian-distributed with mean ∝ √(L·h).

The FA extrema-count formula carries a factor K that relates the mean extrema density to the mean DGD:
- **K = 1 without coupling**, exactly, for a linear retarder;
- **K ≈ 0.82 with strong coupling** (ITU-T G.650.2); 0.805 is Poole & Favin's value, and some scripts here use it.

Applying 0.82 to an uncoupled sample biases Δτ low by 18 %.

**The data decide the regime.** FA L-band ratios are 1 : 1.82 : 3.10 and Sagnac ratios 1 : 2.05 : 3.08, against 1 : 2 : 3 for no coupling and 1 : 1.41 : 1.73 for strong coupling. The earlier FA campaign (10–50 m, O-band) also shows a PMD coefficient in ps/√km that *grows* with L, which is incompatible with √L scaling.

---

## 3. Method 1: Fixed Analyzer

### 3.1 Signal model
Polarized light passes through a retarder (the fiber), then through an analyzer:

    T(ω) = ½ [1 + s_in · R(ω) · s_an]        (Stokes vectors s, Mueller rotation R)

- For a linear retarder, R(ω) rotates s_in about the eigenaxis by φ(ω), so T(ω) contains a term ∝ cos φ(ω).
- Extrema are spaced Δφ = π apart, i.e. Δω = π/Δτ.
- Over a window [λ1, λ2], the number of extrema is N_e = 2·Δτ·Δν, which gives the standard formula:

      Δτ = K · N_e · λ1 · λ2 / ( 2c (λ2 − λ1) )

- **The fringe *contrast* depends on s_in and s_an relative to the eigenaxis.** For some input states the fringes nearly vanish. That is why many random input states are used and the results averaged.

### 3.2 Implementation (as in the code)
**Acquisition:** `OSA_polarizer_works_trace_A_only.py`.
- An AQ6317 OSA via a Prologix GPIB-USB adapter.
- A 3-paddle polarization controller turned by stepper motors (Arduino), with random angles 1–90° per paddle before each sweep.
- 100 sweeps per fiber; `SGL` followed by a fixed 60 s wait; `WDATA`/`LDATA` read-out.
- O-band spectra: 1200–1425 nm. L-band spectra: 1550–1725 nm (1751 points).

> The standard FA chain is source → polarizer → controller → fiber → analyzer → OSA. The exact bench order is not recorded in the code; check it against the lab notebook.

**Reference and difference:** `diff_reference_and_measurement_results.py`.
- The reference is recorded without the fiber and the polarizer, e.g. `PMD_Spectra_1550nm_reference/3.csv`.
- Diff (dB) = Meas (dBm) − Ref (dBm), points matched to the nearest wavelength within 0.05 nm.

**Analysis:** `pmd_sompd_prediction_absorption_all_testing_22_6_2026.py`. Per difference spectrum:
1. **Window:** O-band 1240–1395 nm. The L-band windows end at 1725 nm and are centred at 1640 / 1645 / 1657.5 nm for 10 / 20 / 30 m.
2. **Savitzky–Golay smoothing** in dB, 21 points, 3rd order.
3. **Billauer peak/valley detection** in dB, with a hysteresis threshold Δ chosen by the **stable-plateau** rule:
   - scan Δ from 0.1 to 3.0 dB (200 steps) and record the extrema count N_e(Δ);
   - take the first plateau where N_e stays constant over at least 0.3 dB of Δ;
   - use its centre.

   A plateau means the count no longer depends on the threshold, i.e. noise peaks are rejected but real fringes are not.
4. **Global DGD:** the formula in §3.1 with K = 0.82, λ1 and λ2 being the window edges.
5. **Local DGD** at each neighbouring pair (max ↔ min): Δτ_loc = π / |ω_{n+1} − ω_n|.
6. **PCD:** PCD_i = ΔΔτ_loc / Δω̄ (finite difference); **PCD_rms** = √⟨PCD_i²⟩.
7. **Cross-band prediction** from the O-band:
   - sub-bands of about 7 extrema each, each with a 5th-order polynomial envelope removed in dB;
   - DGD per sub-band from its extrema count, then the slope dΔτ/dω by `np.gradient`;
   - mean slope over sub-bands with at least 5 extrema;
   - first-order Taylor extrapolation to the L-band centre and to 1490 nm (inside the Er absorption band, where the EDF absorbs the probe light).

### 3.3 FA results
From `FINAL_RESULTS_MAG/` and `FINAL_RESULTS_MAG_222_6_2026_v2/`; mean ± std over the polarization states.

| Fiber | O-band Δτ | L-band Δτ | PCD_rms O (median) | PCD_rms L (median) | Predicted from O at L-centre | Predicted at 1490 nm |
|---|---|---|---|---|---|---|
| 10 m | 0.175 ± 0.024 ps | 0.264 ± 0.030 ps | 0.0032 ps² | 0.0176 ps² | 0.246 ± 0.100 ps | 0.217 ± 0.066 ps |
| 20 m | 0.297 ± 0.041 ps | 0.481 ± 0.068 ps | 0.0152 ps² | 0.0858 ps² | 0.642 ± 0.202 ps | 0.498 ± 0.125 ps |
| 30 m | 0.541 ± 0.016 ps | 0.820 ± 0.045 ps | 0.0144 ps² | 0.1461 ps² | 0.949 ± 0.162 ps | 0.771 ± 0.095 ps |

> The thesis figure script `fig_crossband_prediction.py` contains slightly different hard-coded values from an earlier estimator variant. The table above is taken from the summary files on disk.

**Observations:**
- **The DGD rises by about 50 % from the O-band to the L-band** (e.g. 0.541 → 0.820 ps for 30 m). For a uniform retarder that means a group birefringence that grows strongly with wavelength, as expected for a small, highly doped core: geometric (form) birefringence scales roughly as λ² for a weakly guiding elliptical core.
- **PCD_rms from finite differences is a noise-sensitive statistic.** Each PCD_i is a second difference of extrema positions. With a position uncertainty σ_λ, the scatter of PCD_i scales as about σ_λ/Δλ_fringe². Part of PCD_rms is therefore measurement scatter. The signed sub-band slope is better defined.

---

## 4. Method 2: Sagnac loop with an in-loop polarizer

### 4.1 Configuration
```
OBS-15A ──► A (100 %)                C ──► OVP-15 polarizer ──┐
                     [2×2 coupler, 1310/1550 nm]                 │ loop
OSA     ◄── B                        D ──► EDF (10/20/30 m) ──┘
```
- No polarization controller in the loop; the EDF ends are not rotated.
- Single-mode cord from B to the OSA (a multimode cord, used on day 1, gave the same DGD; see §6.4).
- Setup derivation: `SAGNAC_method/EDF_Sagnac_Loop_Setup.pdf`.

### 4.2 Transmission
The clockwise (CW) and counter-clockwise (CCW) beams both pass the polarizer and the EDF, in opposite order. Jones calculus with a linear retarder of retardance φ, at angle θ to the polarizer, and a 50:50 coupler gives at port B:

    T(λ) = ¼ · sin²(2θ) · sin²(φ/2),     φ = 2π ν Δτ  (+ constant),     Λ = λ²/(c·Δτ)

What follows from this:
- **The fringe period depends only on Δτ.** It doesn't depend on θ, on the source polarization, or on which side of the EDF the polarizer sits. **There is no K: the fringe spacing measures Δτ directly.**
- **θ sets only the fringe amplitude.** If the EDF's axis lies close to the polarizer axis, the fringes vanish. Re-laying the lead between polarizer and EDF changes the effective θ.
- **Contrast-limiting effects** (from the setup document's Jones model):
  - coupler split κ: visibility 1.000 at 50:50, 0.956 at 45:55, 0.839 at 40:60;
  - finite polarizer extinction: it lowers the peak but doesn't change the shape;
  - lead retardance between polarizer and EDF: it changes the effective angle.
- **Golub & Simova** (Opt. Lett. 27, 1681, 2002): the same-side output port (our B) has a contrast limited by κ; the reflection port, read through a circulator, does not.

### 4.3 The reference: an instructive mistake
- **Ideal empty loop:** with the polarizer alone (φ = 0), T = 0, so port B is dark and can't serve as a reference.
- **Day 1, short fiber instead of the EDF:** port B was *bright* (−30 dBm peak). The patch cords and pigtails carry a fixed retardance φ_res, of order a radian, from bending, but negligible group delay (Δτ_res ≪ 1/Δν_window). The output is then a nearly flat sin²(φ_res/2)·sin²(2θ_res) that depends on how the cords lie. A second short-fiber reference differed by 9.2 dB in level, and by 0.34 dB rms in ripple shape over 1615–1698 nm.
- **Correct reference ("step 0"):** open the loop, keep the source on A, record P_C and then P_D, and use **R = P_C + P_D**. That is the light entering the loop, independent of the loop's polarization state. It also gives **κ(λ) = P_D/(P_C + P_D)**:

| λ (nm) | 1570 | 1590 | 1610 | 1630 | 1650 | 1670 | 1690 | 1715 |
|---|---|---|---|---|---|---|---|---|
| κ | 0.522 | 0.499 | 0.483 | 0.466 | 0.455 | 0.444 | 0.426 | 0.404 |

  The κ drift (a 1310/1550 nm coupler used up to 1715 nm) reduces visibility by at most about 16 %. It doesn't explain the measured fringe depths of 5–11 dB, which are set mainly by θ and the lead retardance.

### 4.4 Acquisition
Script: `SAGNAC_method/OSA_zajem.py`.
- AQ6317 via a UsbGpib adapter (USBTMC).
- Settings are read back and verified.
- The end of a sweep is detected by polling `SWEEP?` until it reports 0, after it has first reported a running sweep.
- Each trace is checked (declared point count = received count, uniform step, correct span) and re-read if it fails.
- Writes are atomic, and existing files are never overwritten.
- A JSON-lines log records settings and per-sweep metadata.

**Spectral parameters, and why:**

| Parameter | Value | Reason |
|---|---|---|
| RBW | 1.0 nm | Fringe period Λ ≈ 9 nm (30 m) to 25 nm (10 m), so Λ/RBW ≥ 9 and fringe washout is negligible. At 0.2 nm the long-wavelength end (> 1711 nm) dropped below the sensitivity floor (−210 dBm readings). 0.5 nm and 1.0 nm gave the same Δτ (1.095 vs 1.094 ps). |
| Sampling | 1001 points | Step 0.115–0.145 nm, i.e. more than 60 points per fringe |
| Span | 10 m: 1570–1715; 20 m: 1590–1715; 30 m: 1600–1715; step 0: 1570–1715 nm | |
| Sweeps | 5 per fiber | Sweep-to-sweep spread: 0.005–0.012 dB (median) |

### 4.5 Processing
Script: `SAGNAC_method/normalize_reference.py`.
1. **Normalize:** T_dB = S_dB − R_dB, i.e. the ratio of linear powers. This removes the source spectrum, which falls by more than 35 dB from 1590 to 1715 nm. It doesn't change the local fringe depth.
2. **Window 1610–1685 nm:**
   - above about 1685 nm the loop output sits on the OSA noise floor (about −62 dBm at this sensitivity) while the reference is still about 10 dB above it, so the extrema there are noise;
   - below about 1610 nm the EDF's absorption tail (towards the 1530 nm Er peak) adds a curvature that a low-order polynomial can't remove cleanly.
3. **Detrend:** subtract a 3rd-order polynomial in dB, for the EDF absorption, splice and connector loss, and κ(λ).
4. **Three estimators:**
   - **Extrema:** `find_peaks`, prominence ≥ 1 dB, minimum spacing half a fringe. Δτ from neighbouring extrema *of the same kind*: Δτ = λ1λ2 / (c|λ2 − λ1|).
   - **Fourier:** a cubic detrend over ν, linear power, Hann window, zero-padded FFT. The peak of the delay spectrum gives Δτ. Resolution ≈ 1/Δν_window (0.06–0.08 ps here).
   - **Sine fit over optical frequency (main result):** y(u) = a0 + a1·u + b_c·cos(2πτu) + b_s·sin(2πτu), with u = ν − ν̄, fitted to the detrended *linear* transmission.
     - τ is first scanned over 0.5–1.5 × the Fourier value (a linear least-squares fit at each τ), then refined by nonlinear least squares.
     - It uses every sample, not only the extrema, so it stays precise with only about 3 fringes.
     - **Validated** on a synthetic 0.36 ps spectrum with 3 fringes in the window: 0.359 ps, against 0.360 ps for extrema and 0.359 ± 0.11 ps for Fourier.

### 4.6 Results

| Fiber | Sine fit (5 sweeps) | Fourier | Extrema | R² of fit | Fringe depth |
|---|---|---|---|---|---|
| 10 m | 0.3533 ± 0.0001 ps | 0.347 ps | 0.361 ± 0.011 ps | 0.93 | 10.9 dB |
| 20 m | 0.7237 ± 0.0002 ps | 0.694 ps | 0.735 ± 0.060 ps | 0.60 | 9.0 dB |
| 30 m | 1.0881 ± 0.0002 ps | 1.086 ps | 1.089 ± 0.025 ps | 0.75 | 5.1 dB |

(± after the sine fit = sweep-to-sweep std.)

**Linear regression of Δτ against L:**
- slope 0.03674 ps/m, so **Δn_g = 1.10·10⁻⁵**;
- intercept −0.013 ps;
- residual at 20 m: +0.002 ps.

**Uncertainty:**
- **The fit's formal error (about ±0.002 ps) is optimistic.** It assumes independent residuals, while the residuals are correlated: the fringe amplitude envelope varies across the band, which is also why R² < 1.
- **A realistic uncertainty comes from comparing estimators and windows:**
  - 10 m: 0.348–0.353 ps between the 1615–1698 nm and 1600–1715 nm windows;
  - 30 m: 1.088–1.103 ps between 1610–1685 nm and the full span.

  So about ±1–2 % for 10 m and 30 m.
- **20 m: about ±3–4 %.** Its fringe spacing is visibly irregular (11–14 nm), with two anomalously deep minima at 1637 and 1651 nm. That suggests a non-uniform piece (local axis rotation, twist) or lead retardance interfering. FA also places 20 m below its linear trend.

---

## 5. FA vs Sagnac

| Fiber | FA L (K = 1) | Sagnac | Ratio |
|---|---|---|---|
| 10 m | 0.322 ps | 0.353 ps | 1.10 |
| 20 m | 0.586 ps | 0.724 ps | 1.24 |
| 30 m | 1.000 ps | 1.088 ps | 1.09 |

Candidate explanations for the remaining ~9 %:
1. **Different spectral windows.** FA uses about 1550–1725 nm (centre about 1640–1658 nm); Sagnac 1610–1685 nm. The O→L increase shows that Δτ depends strongly on λ, so the windows must match before comparing.
2. **Estimator bias.** The FA count uses the window *edges* in the formula. Partial fringes at the edges and missed shallow extrema bias N_e low.
3. **Fiber layout.** For a short fiber, bend-induced birefringence ∝ (r/R)² changes Δn_g if the coil radius differs between setups.
4. **Common-mode effects** (OSA wavelength scale, temperature) cancel in the comparison and are *not* tested by it.

**Next step:** re-run FA on the same window (1610–1685 nm) with K = 1 and the same sine-fit estimator.

---

## 6. Further experimental notes

### 6.1 Repeatability
Five consecutive Sagnac sweeps: spectra within 0.01 dB, sine-fit Δτ within 0.0002 ps. Source drift over minutes is about 0.4 dB in level, which matters only if the reference is taken long before or after the measurement.

### 6.2 Effect of the input polarization
Changing the source polarization moved the levels by about 0.4 dB but not the fringe positions (the same 1.094 ps). That agrees with the model (§4.2) and with the lab note in `SAGNAC_method/info.txt`.

### 6.3 Fringe depth
5–11 dB, well below the ideal (complete extinction at the minima). The main suspects are θ and the lead retardance. With no polarization controller, θ can only be changed by re-laying the lead between the polarizer and the EDF.

### 6.4 Multimode vs single-mode cord to the OSA
- The cord is outside the interferometer, so it can't change Δτ (confirmed: same result).
- A multimode cord can add modal noise, level changes when moved, and a slight degradation of OSA resolution (larger input aperture).
- Single-mode is preferred.

### 6.5 Sensitivity floor
At the default sensitivity the floor is about −62 dBm. A higher sensitivity setting (`--sens SHI1`) would extend the usable window above 1685 nm at the cost of sweep time; not yet tested.

---

## 7. Second order: PCD

### 7.1 Sagnac attempt
Script: `SAGNAC_method/pcd_sagnac.py`.

**Model:** a chirped sinusoid in ν with a jointly fitted background:

    y = P₃(u) · [1 + b_c cos ψ + b_s sin ψ],     ψ = 2π (τ₀ u + ½ τ₁ u²)

so the local DGD is τ(ν) = τ₀ + τ₁u, and **dΔτ/dω = τ₁/2π**.

**Validation on synthetic data** (Δτ = 1.0 ps, dΔτ/dω = ±1.0·10⁻³ ps², with and without an absorption edge):
- slope recovered to within 1 %, in both the narrow and the wide window;
- removing a polynomial *before* the fit biased the slope by 9–37 % (2nd to 5th order) (the polynomial partly absorbs the chirp), hence the joint fit;
- the extrema-pair method needed the wide window: in 1610–1685 nm it returned less than half the true slope.

**Measured data:**

| Fiber | 1610–1685 nm | Widest window |
|---|---|---|
| 10 m | +2.2·10⁻³ ps² | +1.2·10⁻³ ps² |
| 20 m | −2.9·10⁻³ ps² | −0.7·10⁻³ ps² |
| 30 m | +0.06·10⁻³ ps² | +1.3·10⁻³ ps² |

The sweep-to-sweep spread is (0.04–0.2)·10⁻³ ps².

**Interpretation:** the sign changes between fibers, and the values depend strongly on the window, but the sweeps are highly repeatable. So the error is a deterministic *systematic*, not noise.

In the in-loop-polarizer configuration, wavelength-dependent θ_eff(λ) (lead retardance ∝ 1/λ) and the residual retardance perturb the fringe phase slightly. That is negligible for the mean period, but comparable to or larger than the true quadratic phase term.

**A rough expected magnitude:** a 75 nm window at about 1 ps; a realistic dispersion of Δn_g changes Δτ by only femtoseconds across that window.

**Conclusion:** this configuration measures only wavelength-averaged Δτ, as Golub & Simova state for the conventional Sagnac loop.

### 7.2 What would work: the π-shifted Sagnac (Golub & Simova 2002)
- **Setup:** replace the polarizer with a half-wave plate at 45°, and add a polarization controller to cancel the loop's residual birefringence.
- **Transmission:** T = cos²(δ/2), independent of the DUT axis angle and the input polarization.
- **What it gives:** the phase δ(ω) is recovered point by point from the intensity, so Δτ(ω) = dδ/dω is available locally, down to femtoseconds. A second measurement without the half-wave plate (T = sin²(δ/2)·sin²2α) gives the axis angle α(ω), and with it the full second-order PMD.
- **Cost:** a broadband half-wave plate for 1570–1715 nm and a polarization controller. Useful mainly as an independent check of the FA PCD/SOPMD results.

---

## 8. How to reproduce

**FA** (configure the constants at the top of each script):
1. `OSA_polarizer_works_trace_A_only.py`: reference, then 100 random polarization states per fiber.
2. `diff_reference_and_measurement_results.py`: difference spectra.
3. `pmd_sompd_prediction_absorption_all_testing_22_6_2026.py`: Δτ, PCD, prediction. Review the choice of K (§2.2).

**Sagnac** (in `SAGNAC_method/`, system `python3`, adapter attached with `usbipd attach --wsl --busid 2-9`):
```
python3 OSA_zajem.py --check
python3 OSA_zajem.py --out Sagnac_<L>m_<date> --start <λ1> --stop 1715 \
    --res 1.0 --points 1001 --n 5 --quick-look --note "..."
python3 OSA_zajem.py --out Step0_portC_<date> --start 1570 --stop 1715 \
    --res 1.0 --points 1001 --n 3 --note "step 0 port C"
python3 OSA_zajem.py --out Step0_portD_<date> --start 1570 --stop 1715 \
    --res 1.0 --points 1001 --n 3 --note "step 0 port D"
python3 normalize_reference.py --ref Step0_portC_<date> Step0_portD_<date> --meas Sagnac_<L>m_<date> \
    --out Normalized_<L>m_<date> --wl-min 1610 --wl-max 1685 --detrend 3
python3 pcd_sagnac.py --ref Step0_portC_<date> Step0_portD_<date> \
    --meas Sagnac_10m_<date> Sagnac_20m_<date> Sagnac_30m_<date> --out PCD_<date>
```

**Acquisition caveats (UsbGpib adapter):**
- **No device clear:** it hangs the adapter.
- **A read timeout locks the adapter:** replug and re-attach.
- **An interrupted run leaves one reply queued,** so all later replies are shifted by one. The settings check catches this; replug before continuing.

---

## 9. File map

| What | Where |
|---|---|
| FA raw / reference spectra | `PMD_Spectra_<L>[_1550nm]/`, `PMD_Spectra_*_reference/` |
| FA difference spectra | `DIFF_results_final/PMD_Differences_<L>[_1550nm]/` |
| FA results | `FINAL_RESULTS_MAG/`, `FINAL_RESULTS_MAG_222_6_2026_v2/`, earlier: `PMD_summaries/` |
| FA figures | `fig_crossband_prediction.py`, `fig_pcd_slope.py`, `pcd_ensemble*.png` |
| Sagnac scripts | `SAGNAC_method/OSA_zajem.py`, `normalize_reference.py`, `pcd_sagnac.py` |
| Sagnac data (final) | `SAGNAC_method/Sagnac_{10,20,30}m_18_11_2026/`, `Step0_port{C,D}_18_11_2026/` |
| Sagnac results (final) | `SAGNAC_method/Normalized_*_step0_1610_1685_18_11_2026/` |
| Sagnac day-1 tests | `SAGNAC_method/test_sweep_1..4/`, `Reference_patchcord/`, `Reference_shortfiber_2/`, `Normalized_test*/` |
| PCD attempt | `SAGNAC_method/PCD_*_18_11_2026/` |
| Setup derivation | `SAGNAC_method/EDF_Sagnac_Loop_Setup.pdf`, `notes_setup.md` |

---

## 10. References

1. C. D. Poole, D. L. Favin, *J. Lightwave Technol.* 12(6), 917–929, 1994: fixed-analyzer PMD, extrema counting, K factor.
2. ITU-T G.650.2; IEC 60793-1-48: PMD test methods.
3. J. P. Gordon, H. Kogelnik, *PNAS* 97(9), 4541–4550, 2000: PMD vector formalism, second-order PMD.
4. B. Olsson, M. Karlsson, P. Andrekson, *IEEE Photon. Technol. Lett.* 10, 997, 1998: Sagnac PMD measurement.
5. I. Golub, E. Simova, *Opt. Lett.* 27(19), 1681–1683, 2002: π-shifted Sagnac, first- and second-order PMD.
6. T. A. Birks, P. Morkel, *Appl. Opt.* 27, 3107, 1988: Jones analysis of fiber Sagnac loops.
7. L. Thévenaz, M. Niklès, P. Robert, 1992; Kaczmarek, 2012: loop setups with polarization controller or fiber twist (cited in the setup document).
