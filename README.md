# Area-Efficient Split-DAC SAR ADC Starter Kit

A 10-bit, digitally calibrated **split-capacitor SAR ADC** design and verification kit targeting **45 nm (`gpdk045`, 1.0 V supply)**. By combining a split-capacitor bridge array with sub-radix-2 redundancy and multiplier-free digital calibration (Least-Squares / foreground LMS), the capacitor array shrinks from $1024\,C_u$ per side (conventional binary) to **$64\text{--}128\,C_u$ per side (8×–16× area savings)** while maintaining ~9.6 ENOB even under severe unit-capacitor mismatch ($\sigma_u$ up to 8%).

For a deep dive into the charge-redistribution equations, calibration math, and script internals, see [kit/workflow.md](kit/workflow.md).

---

## Repository Layout

```text
├── README.md                      # Project overview and quick-start guide
└── kit/
    ├── README.md                  # Kit-local copy of the guide
    ├── workflow.md                # Detailed technical walkthrough of the Python & RTL flow
    ├── requirements.txt           # Python dependencies for studies & Streamlit demo
    ├── streamlit_app.py           # Interactive Streamlit live demo (image distortion, FFT, DNL/INL, CSV analyzer)
    ├── python/
    │   ├── sar_model.py           # Behavioral split-DAC model, LS/LMS calibration, Monte Carlo studies, RTL vector export
    │   ├── make_mismatch_sets.py  # Per-die Pelgrom bank mismatch generator for Spectre sweeps
    │   ├── analyze_codes.py       # Spectre/Verilog-A log analyzer (differential & single-ended) -> ENOB, DNL/INL, weights.mem
    │   └── out/                   # Reference CSVs, plots (*.png), and bit-exact FPGA/LMS test vectors
    ├── cadence/
    │   ├── sar_logic.va           # Verilog-A SAR controller + conversion logger (adc_codes.csv)
    │   └── sweep.ocn              # Headless OCEAN sweep script over mismatch_sets.csv
    └── rtl/
        ├── sar_cal.v, tb_sar_cal.v  # Multiplier-free shift-and-add correction datapath + testbench
        └── sar_lms.v, tb_sar_lms.v  # Multiplier-free foreground LMS weight learner + testbench
```

---

## Architectures Compared

| Architecture | Cycles | Array (`MSB \| Bridge \| LSB + Dummy`) | Area / Side | `OUT_FRAC` | Median Calibrated ENOB ($\sigma_u = 3\% \rightarrow 8\%$) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| `report` | 10 | `16,8,4,2,1 \| 32/31 \| 16,8,4,2,1 + 1` | $64.03\,C_u$ | 2 | `9.16` $\rightarrow$ `8.43` bits *(binary gaps cannot be calibrated out)* |
| `unit_bridge` | 11 | `16,8,4,2,1,1 \| 1 \| 16,8,4,2,1` | $64\,C_u$ | 2 | `9.60` $\rightarrow$ `9.49` bits *(minor LSB-node parasitic gap)* |
| `compact_11cycle` | 11 | `16,8,4,2,1 \| 2 \| 32,16,8,4,2,1` | $96\,C_u$ | 2 | `9.64` $\rightarrow$ `9.60` bits *(requires 12-bit output word)* |
| `recommended` | 12 | `32,16,8,4,2,1 \| 2 \| 32,16,8,4,2,1` | $128\,C_u$ | 0 | `9.61` $\rightarrow$ `9.59` bits *(clean 10-bit output, integer caps)* |

*(Data from [kit/python/out/enob_vs_sigma.csv](kit/python/out/enob_vs_sigma.csv).)*

---

## Quick Start

### 1. Interactive Streamlit Demo (Local or Cloud)

Explore capacitor mismatch, uncalibrated vs. calibrated **sample errored images**, live **DNL/INL & FFT** plots, Phase 1 area trade-offs, and **Cadence CSV** analysis in your browser:

```bash
pip install -r kit/requirements.txt
streamlit run kit/streamlit_app.py
```

* **Streamlit Community Cloud**: Point the app entry file to `kit/streamlit_app.py` (with `kit/requirements.txt`).

### 2. Behavioral Modeling & Reference Studies

```bash
cd kit/python
python sar_model.py              # runs all studies and regenerates out/
python sar_model.py --quick      # faster run (8 Monte Carlo chips/point instead of 30)
```

Outputs written to `kit/python/out/`:
* **Trade-off CSVs & plots**: `enob_vs_sigma.csv/.png`, `area_tradeoff.csv/.png`, `fixed_point.csv`, `dnl_inl_recommended_3pct.png`, `lms_convergence.png`
* **RTL verification vectors**: `weights.mem`, `vectors.txt`, `lms_vectors.txt`, `lms_expected.txt`

### 3. RTL Bit-Exact Verification (Icarus Verilog)

```bash
cd kit/rtl
cp ../python/out/{weights.mem,vectors.txt,lms_vectors.txt,lms_expected.txt} .
iverilog -g2005 -o tb_cal tb_sar_cal.v sar_cal.v && vvp tb_cal
iverilog -g2005 -o tb_lms tb_sar_lms.v sar_lms.v && vvp tb_lms
```

Expected output: `0 mismatches` for `sar_cal` (2,000 vectors) and `0 weight mismatches` for `sar_lms` (30,000 training samples).

### 4. Cadence Spectre Mismatch Sweep & Log Analysis

1. Generate per-die capacitor bank mismatch variables (`dp_m32` ... `dn_l1`):
   ```bash
   python kit/python/make_mismatch_sets.py --chips 20 --sigma 3 --out mismatch_sets.csv
   ```
2. Add [kit/cadence/sar_logic.va](kit/cadence/sar_logic.va) to your Virtuoso testbench, update every `EDIT` path and PDK model section in [kit/cadence/sweep.ocn](kit/cadence/sweep.ocn), and run Spectre via OCEAN (`ocean -nograph -replay sweep.ocn`).
3. Analyze ramp + sine `adc_codes.csv` logs (auto-detects differential `[-Vref, +Vref]` and single-ended `[0, Vref]`):
   ```bash
   python kit/python/analyze_codes.py \
       --ramp data/ramp_chip1.csv \
       --sine data/sine_chip1.csv \
       --cycles 31 \
       --out results_chip1
   ```
   Generates `summary.txt`, `weights.mem`, `spectrum.png`, and `dnl_inl.png`.

---

## Bit & Weight Conventions

* **Raw SAR code**: 12 bits for `recommended`, MSB (first decision) first. In `sar_logic.va`, `b[0]` is the first decision; in RTL (`sar_cal.v`, `sar_lms.v`), `raw[11]` is the first decision.
* **`weights.mem`**: 13 lines of 16-bit two's-complement hex in LSB units with `FRAC = 4` fractional bits. Line 0 is the first-decision weight and line 12 is the offset term (offset-shifted for unsigned `[0, 1023]` output in `sar_cal.v`).
* **Corrected output width**: 10 bits by default (`OUT_FRAC = 0`). Use `OUT_FRAC = 2` (12-bit word) in `sar_cal.v` if synthesizing for `compact_11cycle`.

---

## Calibration Constants & Verification Scope

* **PDK placeholders**: Every constant marked `ASSUMPTION` in [kit/python/sar_model.py](kit/python/sar_model.py) (`CU`, `CP_L_UNITS`, `CP_M_UNITS`, `CMP_OFFSET_SIGMA`, Pelgrom `a_c`, capacitor `density`) is a placeholder—replace them with extracted `gpdk045` measurements before taping out.
* **Tested components**:
  * `sar_model.py`, `make_mismatch_sets.py`, `analyze_codes.py` (tested on synthetic single-ended and differential logs), and `streamlit_app.py` (tested via Streamlit `AppTest` across presets).
  * `sar_cal.v` and `sar_lms.v` were verified bit-exact against `sar_model.py` using Icarus Verilog 12.
  * `kit/cadence/sar_logic.va` and `kit/cadence/sweep.ocn` have **not** been executed on Spectre in this environment; verify PDK paths, model sections, and Verilog-A syntax on your Cadence installation.
