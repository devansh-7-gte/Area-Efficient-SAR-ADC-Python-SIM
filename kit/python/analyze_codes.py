"""
analyze_codes.py - turn Cadence conversion logs into results and FPGA weights.

Input files are the adc_codes.csv written by sar_logic.va (columns vin,code;
code = raw word, MSB first). Supports both fully differential inputs
([-Vref, +Vref], as logged by sar_logic.va) and single-ended inputs
([0, Vref], as in sar_model.py), auto-detected by default. You need:
    --ramp  a slow-ramp run (training data for the calibration)
    --sine  a coherent sine run (N conversions, M cycles, M prime)

    python3 analyze_codes.py --ramp data/ramp_chip1.csv --sine data/sine_chip1.csv \
                             --cycles 31 --out results_chip1

Writes to --out:
    summary.txt     ENOB/SNDR before and after calibration, learned weights,
                    and the recovered mismatch (learned / design weight - 1)
    weights.mem     fixed-point weights for rtl/sar_cal.v (unsigned output)
    spectrum.png    output spectra, uncalibrated vs calibrated
    dnl_inl.png     from the ramp (code-density) - use an over-ranging ramp
                    of >= 32 conversions per code for a meaningful histogram

Note on what "uncalibrated" means: the raw bits weighted with the design
weights (caps as drawn, no parasitics, no mismatch).
"""
import argparse
import os
import numpy as np
import sar_model as m


def load(path, nb):
    d = np.genfromtxt(path, delimiter=",", names=True)
    if d.size == 0:
        raise ValueError(f"{path} contains no data rows")
    vin = np.atleast_1d(d["vin"]).astype(float)
    code = np.atleast_1d(d["code"]).astype(int)
    bits = ((code[:, None] >> np.arange(nb - 1, -1, -1)) & 1).astype(np.int8)
    return vin, bits


def resolve_scale(mode, v_r, v_s, vref):
    if mode == "auto":
        mode = "diff" if min(float(v_r.min()), float(v_s.min())) < -0.05 * vref else "single"
    vmin = -vref if mode == "diff" else 0.0
    vmax = vref
    fs = vmax - vmin
    lsb = fs / 2**m.NBITS_OUT
    return mode, vmin, vmax, lsb


def design_weights(arch="recommended", mode="single", vref=m.VREF):
    a = m.ARCHS[arch]
    w, _ = m.effective_weights(np.array(a["msb"], float), np.array(a["lsb"], float),
                               float(a["dummy"]), a["bridge"], 0.0, 0.0)
    if mode == "diff":
        return np.append(2.0 * vref * w, -vref * w.sum())
    return np.append(vref * w, 0.0)


def to_code_fs(v, vmin, lsb, frac=0):
    s = 2**frac
    return np.clip(np.floor((v - vmin) / lsb * s + 1e-9),
                   0, 2**m.NBITS_OUT * s - 1).astype(int)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ramp", required=True)
    ap.add_argument("--sine", required=True)
    ap.add_argument("--cycles", type=int, required=True, help="M: sine cycles in the record")
    ap.add_argument("--arch", default="recommended", choices=list(m.ARCHS))
    ap.add_argument("--mode", default="auto", choices=("auto", "single", "diff"),
                    help="input range: diff=[-vref,+vref], single=[0,vref]")
    ap.add_argument("--vref", type=float, default=m.VREF, help="reference voltage (V)")
    ap.add_argument("--frac", type=int, default=4, help="fractional bits of FPGA weights")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    arch_cfg = m.ARCHS[a.arch]
    nb = len(arch_cfg["msb"]) + len(arch_cfg["lsb"])
    out_frac = arch_cfg["out_frac"]

    v_r, b_r = load(a.ramp, nb)
    v_s, b_s = load(a.sine, nb)
    n = len(v_s)
    if n & (n - 1):
        print(f"warning: {n} sine samples is not a power of two; trim the record")
    k = a.cycles
    if not (0 < k < n // 2):
        raise ValueError(f"--cycles ({k}) must satisfy 0 < cycles < {n // 2}")

    mode, vmin, vmax, lsb = resolve_scale(a.mode, v_r, v_s, a.vref)
    fs = vmax - vmin
    w_des = design_weights(a.arch, mode, a.vref)

    keep = (v_r > vmin + 0.005 * fs) & (v_r < vmax - 0.005 * fs)     # drop clipped ends
    if keep.sum() < max(10, b_r.shape[1] + 1):
        keep = np.ones_like(v_r, dtype=bool)
    w_ls = m.fit_least_squares(b_r[keep], v_r[keep])

    e0, s0 = m.enob_from_codes(to_code_fs(m.reconstruct(b_s, w_des), vmin, lsb, out_frac), k)
    e1, s1 = m.enob_from_codes(to_code_fs(m.reconstruct(b_s, w_ls), vmin, lsb, out_frac), k)

    lines = [
        f"arch {a.arch}, mode {mode} ([{vmin:+.3g}, {vmax:+.3g}] V), sine samples {n}, cycles {k}",
        f"uncalibrated: SNDR {s0:.2f} dB  ENOB {e0:.2f}",
        f"calibrated:   SNDR {s1:.2f} dB  ENOB {e1:.2f}",
        "",
        "bit  design_w(LSB)  learned_w(LSB)  recovered_error(%)",
    ]
    for i in range(len(w_des) - 1):
        lines.append(f"{i:3d}  {w_des[i]/lsb:12.3f}  {w_ls[i]/lsb:13.3f}"
                     f"  {100*(w_ls[i]/w_des[i]-1):+9.3f}")
    lines.append(f"offset term: {(w_ls[-1] - w_des[-1])/lsb:+.3f} LSB"
                 f" (hw offset {(w_ls[-1] - vmin)/lsb:+.3f} LSB)")
    summary = "\n".join(lines) + "\n"
    with open(os.path.join(a.out, "summary.txt"), "w") as fh:
        fh.write(summary)
    print(summary, end="")

    w_hw = w_ls.copy()
    w_hw[-1] -= vmin
    wq = np.round(w_hw / lsb * 2**a.frac).astype(int)
    if wq.min() < -(1 << 15) or wq.max() >= (1 << 15):
        raise ValueError(f"quantized weights [{wq.min()}, {wq.max()}] overflow signed 16-bit")
    with open(os.path.join(a.out, "weights.mem"), "w") as fh:
        for v in wq:
            fh.write(f"{v & 0xFFFF:04x}\n")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("warning: matplotlib not installed; skipping PNG plots")
        return

    fig, ax = plt.subplots(figsize=(8, 4))
    for name, w in (("uncalibrated", w_des), ("calibrated", w_ls)):
        c = to_code_fs(m.reconstruct(b_s, w), vmin, lsb, out_frac).astype(float)
        sp = np.abs(np.fft.rfft(c - c.mean()))**2
        sp_norm = sp / max(float(sp.max()), 1e-30)
        ax.plot(np.arange(sp.size) / n, 10 * np.log10(np.maximum(sp_norm, 1e-20)),
                lw=.7, label=name)
    ax.set_xlabel("frequency / fs"); ax.set_ylabel("dBFS (rel. to signal)")
    ax.set_ylim(-130, 5); ax.grid(alpha=.3); ax.legend()
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "spectrum.png"), dpi=150)
    plt.close(fig)

    if len(v_r) >= 2**m.NBITS_OUT * 8:
        fig, axs = plt.subplots(2, 2, figsize=(10, 5.5), sharex=True)
        for j, (name, w) in enumerate((("uncalibrated", w_des), ("calibrated", w_ls))):
            dnl, inl = m.dnl_inl(to_code_fs(m.reconstruct(b_r, w), vmin, lsb, frac=0))
            axs[0, j].plot(dnl, lw=.6); axs[0, j].set_title(f"DNL {name} (pk {np.abs(dnl).max():.2f})")
            axs[1, j].plot(inl, lw=.6); axs[1, j].set_title(f"INL {name} (pk {np.abs(inl).max():.2f})")
        fig.tight_layout(); fig.savefig(os.path.join(a.out, "dnl_inl.png"), dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    main()
