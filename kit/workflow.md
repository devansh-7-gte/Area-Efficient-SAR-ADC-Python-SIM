# Area-Efficient SAR ADC — Python Workflow & Code Guide

This document explains the behavioral modeling, area/mismatch trade-off analysis, digital calibration, and Cadence/RTL integration implemented in [`python/`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/).

---

## 1. End-to-End Workflow

The starter kit uses Python at both ends of the design flow: **pre-layout sizing & RTL vector generation** ([`sar_model.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py)) and **post-Spectre Monte Carlo mismatch injection & log calibration** ([`make_mismatch_sets.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/make_mismatch_sets.py), [`analyze_codes.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/analyze_codes.py)).

```mermaid
flowchart LR
    SM["sar_model.py (Phase 1 & 4)"] -->|"CSVs + PNGs"| OUT["python/out/"]
    SM -->|"weights.mem, vectors.txt, lms_*.txt"| RTL["rtl/sar_cal.v & rtl/sar_lms.v"]
    MM["make_mismatch_sets.py (Phase 3)"] -->|"mismatch_sets.csv"| OCN["cadence/sweep.ocn"]
    OCN -->|"Spectre + sar_logic.va"| LOG["adc_codes.csv (ramp & sine)"]
    LOG --> AC["analyze_codes.py"]
    AC -->|"summary.txt, spectrum.png, dnl_inl.png"| RES["results/"]
    AC -->|"calibrated weights.mem"| RTL
```

---

## 2. Why Split-DAC + Redundancy Saves Area (`ARCHS`)

A conventional 10-bit binary-weighted SAR ADC needs $2^{10} = 1024\,C_u$ per side. Splitting the array with a series bridge capacitor $C_b$ cuts total capacitance to $64\text{--}128\,C_u$ per side (8×–16× smaller). Shrinking $C_u$ further reduces area, but increases Pelgrom mismatch ($\sigma_u = A_C / \sqrt{\text{Area}}$).

[`ARCHS`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py#L63-L72) compares four topologies:

| Architecture | Cycles | MSB Array ($C_u$) | Bridge $C_b$ ($C_u$) | LSB Array ($C_u$) | Dummy ($C_u$) | Total $C_u$ / side | `out_frac` | Key Trade-off |
| :--- | :---: | :--- | :---: | :--- | :---: | :---: | :---: | :--- |
| `report` | 10 | `16,8,4,2,1` (31) | $32/31$ | `16,8,4,2,1` (31) | 1 | 64.03 | 2 | Pure binary weights; mismatch causes unrecoverable missing decision levels; fractional bridge is hard to match. |
| `unit_bridge` | 11 | `16,8,4,2,1,1` (32) | $1$ | `16,8,4,2,1` (31) | 0 | 64 | 2 | Minimum area with integer caps, but LSB parasitic $C_{pL}$ leaves a small gap at the MSB/LSB boundary. |
| `compact_11cycle` | 11 | `16,8,4,2,1` (31) | $2$ | `32,16,8,4,2,1` (63) | 0 | 96 | 2 | 25% smaller than `recommended` with strong redundancy (~9.6 ENOB at 8% $\sigma_u$); ~0.95 LSB raw step requires 12-bit output (`out_frac=2`). |
| `recommended` | 12 | `32,16,8,4,2,1` (63) | $2$ | `32,16,8,4,2,1` (63) | 0 | 128 | 0 | Integer unit caps, full MSB redundancy (~0.5 LSB raw step), clean 10-bit output (`out_frac=0`), ~9.6 ENOB even at 8% $\sigma_u$. |

---

## 3. Behavioral Model Details ([`sar_model.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py))

### 3.1 Capacitor Mismatch & Charge Redistribution
* **`draw_caps(units, sigma_u, rng)`** ([lines 78–88](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py#L78-L88)): Models a bank of $k$ integer unit caps as the sum of $k$ independent $\mathcal{N}(1, \sigma_u^2)$ draws (so relative mismatch scales as $\sigma_u / \sqrt{k}$). Fractional bridge caps use $\mathcal{N}(k, (k \sigma_u / \sqrt{k})^2)$.
* **`effective_weights(msb, lsb, dummy, cb, cp_l, cp_m)`** ([lines 91–112](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py#L91-L112)): Computes exact split-array weights including top-plate parasitics $C_{pM}$ (comparator node) and $C_{pL}$ (LSB node):
  $$C_L = \sum \text{lsb} + \text{dummy} + C_{pL}, \quad C_M = \sum \text{msb} + C_{pM}, \quad D = C_L C_M + C_b (C_L + C_M)$$
  $$w_{\text{msb}} = \frac{m_i (C_L + C_b)}{D}, \qquad w_{\text{lsb}} = \frac{l_j C_b}{D}$$
  Because bottom-plate sampling charges all switchable capacitors (including `dummy`), parasitics attenuate both $V_{\text{in}}$ and the DAC identically; dividing by $g = \sum w + \text{dummy} \cdot C_b / D$ normalizes the weights directly against $V_{\text{in}}$. It also returns $C_{\text{node}} = C_M + (C_b \parallel C_L)$ for $kT/C$ noise.

### 3.2 Die Model & Conversion Loop (`Chip`)
* **[`Chip.__init__`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py#L118-L137)**: Instantiates one die with random cap mismatch, actual parasitic weights `self.w`, ideal uncalibrated weights `self.w_nom` ($C_{pL} = C_{pM} = 0$, no mismatch), $kT/C$ noise $\sqrt{kT / (C_{\text{node}} C_u)}$, and comparator offset $\mathcal{N}(0, \sigma_{\text{off}}^2)$.
* **[`Chip.convert`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py#L139-L151)**: Samples $V_s = V_{\text{in}} + n_{kT/C}$, then steps through `self.w` MSB-first, adding comparator noise (`CMP_NOISE = 0.15 mV`) and static offset (`CMP_OFFSET_SIGMA = 3 mV`) at each bit decision. Returns an `(n_samples, n_cycles)` matrix of `{0, 1}` bits.

### 3.3 Calibration Algorithms
* **Least Squares (`fit_least_squares`)** ([lines 162–164](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py#L162-L164)): Builds `design_matrix(bits)` $= [\mathbf{b}, \mathbf{1}]$ and solves $\min_w \| [\mathbf{b}, \mathbf{1}] w - v_{\text{true}} \|_2$. The final weight absorbs comparator offset.
* **Floating-Point & Fixed-Point LMS (`fit_lms`, `lms_fixed`)** ([lines 167–181](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py#L167-L181), [337–351](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py#L337-L351)): Foreground SGD with known training input and power-of-two step $\mu = 2^{-\text{MU\_SHIFT}}$ (`MU_SHIFT = 6`). Because raw bits are `0`/`1`, the update $W_i \leftarrow W_i + b_i (e \gg \mu_{\text{shift}})$ uses **only shifts and gated adds (no multipliers)**. `lms_fixed` keeps weights with `frac + extra` ($4 + 8 = 12$) fractional bits so small updates do not underflow, matching [`rtl/sar_lms.v`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/rtl/sar_lms.v) bit-for-bit.

### 3.4 Studies & Exports (`main()`)
Running `python sar_model.py` (with `--quick` for 8 chips/point instead of 30) executes:
1. **`study_sigma`** $\to$ [`enob_vs_sigma.csv`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/out/enob_vs_sigma.csv): Sweeps $\sigma_u \in [0.25\%, 8\%]$ across all 4 architectures using coherent FFT (`sine_test`, `enob_from_codes`).
2. **`study_fixed_point`** $\to$ [`fixed_point.csv`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/out/fixed_point.csv): Sweeps weight quantization `frac_bits` $0\dots 8$ on `recommended` at $\sigma_u = 3\%$ (showing saturation near 9.60 ENOB by 3–4 fractional bits).
3. **`study_area`** $\to$ [`area_tradeoff.csv`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/out/area_tradeoff.csv): Sweeps $C_u \in [0.25, 50]\,\text{fF}$ using placeholder Pelgrom $A_C = 1.0\,\%\!\cdot\!\mu\text{m}$ and density $2.0\,\text{fF}/\mu\text{m}^2$, showing where thermal $kT/C$ noise vs mismatch dominates area.
4. **`export_fpga_vectors`** $\to$ [`weights.mem`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/out/weights.mem), [`vectors.txt`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/out/vectors.txt): 16-bit signed hex weights (`frac=4`) and 2000 bit-exact test vectors for [`rtl/sar_cal.v`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/rtl/sar_cal.v).
5. **`export_lms_vectors`** $\to$ [`lms_vectors.txt`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/out/lms_vectors.txt), [`lms_expected.txt`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/out/lms_expected.txt): 30,000 training vectors and final 32-bit learned weights for [`rtl/sar_lms.v`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/rtl/sar_lms.v).
6. **`plots`** $\to$ `enob_vs_sigma.png`, `area_tradeoff.png`, `dnl_inl_recommended_3pct.png` (code-density histogram on an over-ranging ramp via `dnl_inl`), and `lms_convergence.png`.

---

## 4. Cadence Integration ([`make_mismatch_sets.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/make_mismatch_sets.py) & [`analyze_codes.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/analyze_codes.py))

1. **Generate per-die bank mismatches**:
   ```bash
   python make_mismatch_sets.py --chips 20 --sigma 3 --out mismatch_sets.csv
   ```
   Emits 26 columns (`dp_m32`..`dp_l1`, `dn_m32`..`dn_l1`) scaled by $\sigma_u / \sqrt{k}$ for [`cadence/sweep.ocn`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/cadence/sweep.ocn).

2. **Analyze Spectre conversion logs**:
   [`cadence/sar_logic.va`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/cadence/sar_logic.va) logs `vin,code` where `vin = V(vinp) - V(vinn)` and `code` is the 12-bit MSB-first raw word.
   ```bash
   python analyze_codes.py --ramp data/ramp_chip1.csv --sine data/sine_chip1.csv \
                           --cycles 31 --out results_chip1
   ```
   * Auto-detects **differential** (`[-Vref, +Vref]`, 2 V full-scale) vs **single-ended** (`[0, Vref]`, 1 V full-scale) inputs (override with `--mode diff|single`, `--vref`, `--arch`).
   * Drops 0.5% clipped ends of the ramp, fits LS weights, evaluates uncalibrated vs calibrated SNDR/ENOB on the coherent sine run, computes DNL/INL when the ramp has $\ge 8\times 2^{10}$ samples, and writes `summary.txt`, `weights.mem` (offset-shifted for unsigned `sar_cal.v` output), `spectrum.png`, and `dnl_inl.png`.

---

## 5. Fixes Applied to the Python Code

* **[`analyze_codes.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/analyze_codes.py)**:
  * Added differential input range support (`[-Vref, +Vref]` via `--mode auto|single|diff` and `--vref`), fixing ramp end-trimming, differential nominal `design_weights`, unsigned `to_code_fs` mapping, and `weights.mem` offset shifting so real `sar_logic.va` differential logs do not clip negative half-cycles or report false ~100% weight errors.
  * Added `--arch` support (using the architecture's `nb` and `out_frac`), input validation (`--cycles`, empty CSVs, 16-bit weight overflow, spectrum division-by-zero), and graceful fallback if `matplotlib` is absent.
* **[`sar_model.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/sar_model.py)**:
  * Updated module docstring (`Two` $\to$ `Four architectures`), made `Chip.convert` safe for scalar/ND inputs, added zero-division/empty-histogram/code-width guards in `enob_from_codes` and `dnl_inl`, added signed 16-bit overflow checking in `export_fpga_vectors`, parameterized `extra`/`mu_shift` consistently in `export_lms_vectors`, and added `matplotlib` `ImportError` handling + figure closing in `plots()`.
* **[`make_mismatch_sets.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/python/make_mismatch_sets.py)**:
  * Added `--chips`/`--sigma` validation and an optional `--out` flag writing LF (`\n`) line endings for cross-platform compatibility with OCEAN on Linux.

---

## 6. Interactive Streamlit Live Demo ([`streamlit_app.py`](file:///c:/Users/DEVANSH/Downloads/sar_adc_starter_kit/kit/streamlit_app.py))

Launch locally with:
```bash
pip install -r kit/requirements.txt
streamlit run kit/streamlit_app.py
```

Provides four interactive tabs:
1. **Sample Errored Image Demo**: Quantizes a built-in gradient/radial test pattern (or uploaded PNG/JPG) through the mismatched split-DAC `Chip`, showing uncalibrated vs. calibrated reconstruction, amplified error maps, PSNR, and max LSB error.
2. **DNL / INL & FFT Diagnostics**: Live coherent sine FFT, ramp code-density DNL/INL, recovered capacitor mismatch table, and downloadable `weights.mem`.
3. **Area vs. Mismatch Trade-off**: Displays the Phase 1 Monte Carlo plots and `fixed_point.csv` table from `python/out/`.
4. **Cadence CSV Analyzer**: Runs the `analyze_codes.py` differential/single-ended calibration flow on uploaded `adc_codes.csv` files or a built-in synthetic errored differential log.


