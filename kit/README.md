# SAR ADC starter kit (gpdk045, 10-bit, 12-cycle redundant split DAC)

Companion to the doc "SAR ADC Project — 45 nm Review & 4-Phase Build Guide".

## Layout

    python/sar_model.py          behavioural model + calibration + studies (Phase 1, 4)
    python/make_mismatch_sets.py per-die cap-bank mismatch for Cadence (Phase 3)
    python/analyze_codes.py      Cadence logs -> ENOB, DNL/INL, recovered mismatch, weights.mem
    python/out/                  results quoted in the doc (plots, CSVs, FPGA vectors)
    cadence/sar_logic.va         Verilog-A SAR controller + conversion logger (Phase 2, 3)
    cadence/sweep.ocn            headless OCEAN sweep over mismatch sets (Phase 3)
    rtl/sar_cal.v, tb_sar_cal.v  multiplier-free correction datapath + bit-exact test
    rtl/sar_lms.v, tb_sar_lms.v  foreground LMS weight learner + bit-exact test

## Quick start

    cd python
    pip install numpy matplotlib          # if needed
    python3 sar_model.py                  # ~10 s, rewrites out/

    cd ../rtl
    cp ../python/out/{weights.mem,vectors.txt,lms_vectors.txt,lms_expected.txt} .
    iverilog -g2005 -o tb_cal tb_sar_cal.v sar_cal.v && vvp tb_cal
    iverilog -g2005 -o tb_lms tb_sar_lms.v sar_lms.v && vvp tb_lms

Expected: "0 mismatches" and "0 weight mismatches".

## What was tested

- Python model, mismatch-set generator and analysis script: run and checked
  (analysis script on synthetic logs in the same format sar_logic.va writes).
- RTL: Icarus Verilog 12, bit-exact against the Python fixed-point reference.
- sar_logic.va and sweep.ocn: NOT tested - no Cadence was available. Expect to
  fix paths (every EDIT in sweep.ocn), the gpdk045 model-file section names,
  and possibly small Verilog-A details on your Spectre version.

## Before you trust the model numbers

Every constant marked ASSUMPTION in sar_model.py is a placeholder (Pelgrom
A_C, capacitor density, parasitics, comparator offset). Replace them with your
Phase 1 measurements and re-run.

## Bit and weight conventions

- Raw code: 12 bits, MSB (first decision) first. In sar_logic.va, b[0] is the
  first decision; in the RTL, raw[11] is the first decision.
- weights.mem: 13 lines, 16-bit two's complement hex, LSB units with 4
  fractional bits. First line = first-decision weight, last line = offset.
- Corrected output: 10 bits. (The 11-cycle compact design in sar_model.py
  needs OUT_FRAC = 2, i.e. a 12-bit word; set that parameter in sar_cal.v.)
