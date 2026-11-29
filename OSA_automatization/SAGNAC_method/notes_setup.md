# Sagnac PMD measurement: setup notes

State as of 2026-11-17. Folder: `PMD/OSA_automatization/SAGNAC_method/`
(from Windows: `\\wsl$\Ubuntu\home\katarina\PMD\OSA_automatization\SAGNAC_method`).

## Setup

- OSA: ANDO AQ6317 (serial 00914804).
- Measurement: Sagnac loop with the EDF in the loop. The DGD is read from the spacing of the spectral fringes.
- Reference: the EDF is replaced by a short regular fiber, and everything else stays the same.
- GPIB adapter: UsbGpib type (USBTMC, USB ID `03eb:2065`). It is not a Prologix: there is no `/dev/ttyUSB0` and no `++` commands.
  - VISA name: `USB0::1003::8293::ANDO_AQ6317__00914804_MR01.30__OR01.25::0::INSTR`
- Attach the adapter to WSL from Windows: `usbipd attach --wsl --busid 2-9`
- A udev rule lets the user open the device without root: `/etc/udev/rules.d/99-usbgpib.rules`, `MODE="0666"` for `03eb:2065`.
- Python: system `/usr/bin/python3` (pyvisa 1.11.3, pyvisa-py 0.5.1, pyusb 1.2.1, numpy, scipy, matplotlib). The repo's `.venv` is not used.

## Adapter quirks (important)

- **Device clear (`dev.clear()`) is not supported.** It leaves the adapter hanging, and every later command times out. `OSA_zajem.py` never sends it.
- **A read that times out locks the adapter up.** Only unplugging the adapter and running `usbipd attach` again fixes it.
- **Serial poll (`read_stb`) is not supported.** The end of a sweep is detected by polling `SWEEP?` instead (0 = stopped).
- **Don't stop a run with Ctrl-C while it is talking to the OSA.** An unread reply stays in the adapter, and every later answer is shifted by one. The settings check in `OSA_zajem.py` catches this and stops before taking data. Fix: replug the adapter.
- Recovery in all cases: replug the adapter, run `usbipd attach --wsl --busid 2-9`, then `python3 OSA_zajem.py --check`.

## Scripts

### `OSA_zajem.py`: acquisition

```
python3 OSA_zajem.py --check
python3 OSA_zajem.py --out <folder> --start 1600 --stop 1715 --res 1.0 --points 1001 --n 3 --quick-look --note "..."
```

- Sends the settings, reads them back, and stops if they don't match.
- Each sweep is saved as `<folder>/1.csv`, `2.csv`, … in the old CSV layout: a header row, a point-count row, then `wavelength;level` rows.
- Existing files are never overwritten, so rerunning the same command continues an interrupted run.
- `acquisition_log.jsonl` records the settings, the note, and for each sweep its duration, read attempts and level range.
- `--quick-look` prints a rough Fourier DGD estimate after each sweep. It is only a sanity check.
- `--simulate` runs everything without instruments.

### `normalize_reference.py`: normalization and DGD

```
python3 normalize_reference.py --ref Reference_patchcord --meas <folder> --out <new folder> --wl-min 1615 --wl-max 1698
```

1. Averages the reference sweeps in linear power.
2. Computes T = measured − reference (in dB) and removes the remaining slope with a polynomial (`--detrend 2`).
3. Finds the maxima and minima and computes DGD = λ1·λ2 / (c·|λ2−λ1|) from neighbouring extrema of the same kind.
4. Also gives a Fourier DGD estimate.

Output: a CSV and a PNG per measurement, plus `summary.csv`. The script stops if any output file already exists.

Normalization removes the source shape: the source falls about 34 dB from 1600 to 1715 nm. It does not deepen the fringes; their depth is set by the polarization. What it gives is symmetric, evenly spaced extrema.

## Settings that work

- **Range 1600–1715 nm, resolution 1.0 nm, 1001 points.** The sweep takes about 18 s.
  - At 1.0 nm there are no points below the detection limit.
  - The fringes are about 9 nm apart at about 1.1 ps, so 1.0 nm resolves them. 0.5 nm gives the same DGD.
- **Avoid 0.2 nm** without higher sensitivity: points above about 1711 nm fall below the detection limit (−210 dBm). `--sens SHI1` was not tried.
- **Analyse 1615–1698 nm.** Above about 1695 nm the fringes disappear into noise, and the noise creates fake extrema.
- **Use `Reference_patchcord` as the reference.**
  - It is about 9 dB stronger than `Reference_shortfiber_2`.
  - It gives half the extrema spread.
- **Take the reference right before or after the EDF sweeps**, with nothing else changed in between. The level drifted about 0.4 dB over a few minutes.

## Data so far (all 2026-11-17)

| Folder | What | Result |
|---|---|---|
| `test_sweep_1` | EDF, 0.5 nm, 1600–1720 nm | quick DGD 1.095 ps |
| `test_sweep_2` | EDF, 0.2 nm, 1600–1715 nm | 14 points below the detection limit; quick DGD wrong |
| `test_sweep_3` | EDF, 1.0 nm, 1600–1715 nm | quick DGD 1.094 ps, fringe depth about 5 dB |
| `test_sweep_4` | as sweep 3, polarization changed slightly | quick DGD 1.094 ps; levels changed by about 0.4 dB, fringes did not |
| `Reference_patchcord` | 3 sweeps, short fiber instead of EDF | spread 0.012 dB between sweeps; **use this one** |
| `Reference_shortfiber_2` | 3 sweeps, shorter fiber, not coiled | 9 dB weaker; points below the detection limit above 1702 nm |
| `Normalized_test` | sweeps 3 and 4 normalized, full range | fake extrema above 1695 nm |
| `Normalized_test_1615_1698` | same, 1615–1698 nm, reference 1 | DGD 1.093 ± 0.060 / 1.097 ± 0.052 ps (extrema), 1.096 / 1.089 ps (Fourier) |
| `Normalized_test_ref2_1615_1698` | same, reference 2 | 1.099 ± 0.086 / 1.115 ± 0.097 ps (extrema) |

Sweeps 3 and 4 were taken before both references, and the fiber swap may have disturbed the loop. For final results, take the EDF sweeps and the reference back to back.

## Possible next steps

- Real measurement runs (several sweeps), each with its own reference taken right after.
- Optional check: measure the source directly into the OSA (same settings). Short-fiber reference ÷ direct source gives the response of the coupler and polarizer by themselves.
- For deeper fringes, adjust the polarization for maximum contrast. Normalization doesn't increase the depth.
