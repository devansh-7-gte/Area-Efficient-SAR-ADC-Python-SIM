"""
sar_model.py - behavioural model of a split-capacitor SAR ADC with
least-squares / LMS digital calibration.

Phase 1 of the project. No transistors: capacitor mismatch, bridge and
parasitic capacitance, kT/C noise and comparator noise/offset are modelled
directly, so you can size the unit capacitor BEFORE drawing anything in
Cadence, and later check the Cadence results against this model.

Four architectures are compared:

  report       10 cycles. 5-bit MSB array | fractional bridge (32/31 Cu) |
               5-bit LSB array + dummy. The design in the current report.
               Binary weights leave no margin: when mismatch makes a weight
               too big, a range of inputs collapses onto one code and no
               digital calibration can get that information back.
  unit_bridge  11 cycles. MSB array with one redundant unit cap | 1 Cu
               bridge | 5-bit LSB array, no dummy. Smallest array (64 Cu)
               but a small gap remains at the MSB/LSB boundary set by the
               parasitic on the LSB node.
  compact_11cycle  11 cycles. 5-bit MSB array (31 Cu) | 2 Cu bridge | 6-bit
               LSB array (63 Cu), no dummy, 96 Cu. Raw step ~0.95 LSB, so it
               needs 2 extra fractional output bits (OUT_FRAC = 2) and still
               shows DNL spikes near +1 LSB. Smaller-area alternative.
  recommended  12 cycles. 6-bit MSB array (63 Cu) | 2 Cu bridge (two unit
               caps in parallel) | 6-bit LSB array (63 Cu), no dummy, 128 Cu.
               Every cap is a whole number of unit caps; the LSB array spans
               about two MSB units, so every MSB decision has redundancy, and
               the raw step is ~0.5 LSB, so the corrected output is a plain
               10-bit word with clean DNL.

Corrected output word: 10 bits + OUT_FRAC fractional bits (OUT_FRAC = 0 for
the recommended design).

Run:
    python3 sar_model.py            # all studies, writes ./out/*.png, *.csv
    python3 sar_model.py --quick    # fewer Monte Carlo chips

Every constant marked ASSUMPTION is a placeholder. Replace it with what you
measure from gpdk045 in Phase 1 (Monte Carlo of two unit caps, comparator
noise transient-noise sim, extracted parasitics).
"""

import argparse
import os
import numpy as np

KT = 1.380649e-23 * 300.0          # J, 27 C

# ----------------------------------------------------------------------------
# Default design point (gpdk045, core devices)
# ----------------------------------------------------------------------------
VREF = 1.0                 # V. gpdk045 core supply is 1.0 V; Vref = VDD here
NBITS_OUT = 10
LSB = VREF / 2**NBITS_OUT  # 0.977 mV
OUT_FRAC = 0               # fractional bits kept in the corrected output word
CU = 5e-15                 # F, unit capacitor            ASSUMPTION
CP_L_UNITS = 0.5           # parasitic on LSB-array top node, in Cu   ASSUMPTION
CP_M_UNITS = 1.0           # parasitic on comparator node, in Cu      ASSUMPTION
CMP_NOISE = 0.15e-3        # V rms input-referred comparator noise    TARGET (~0.15 LSB)
CMP_OFFSET_SIGMA = 3e-3    # V, sigma of comparator offset per chip   ASSUMPTION

ARCHS = {
    #            MSB-array caps (units)   LSB-array caps   bridge (units)
    # out_frac = fractional bits in the corrected output word. Each design gets
    # the word that suits it: non-binary sums with a ~1 LSB raw step lose
    # ~0.3 ENOB if rounded straight to 10 bits, so they keep 2 extra bits.
    "report":      dict(msb=[16, 8, 4, 2, 1],    lsb=[16, 8, 4, 2, 1],     bridge=32 / 31, dummy=1, out_frac=2),
    "unit_bridge": dict(msb=[16, 8, 4, 2, 1, 1], lsb=[16, 8, 4, 2, 1],     bridge=1.0,     dummy=0, out_frac=2),
    "compact_11cycle": dict(msb=[16, 8, 4, 2, 1], lsb=[32, 16, 8, 4, 2, 1], bridge=2.0,    dummy=0, out_frac=2),
    "recommended": dict(msb=[32, 16, 8, 4, 2, 1], lsb=[32, 16, 8, 4, 2, 1], bridge=2.0,    dummy=0, out_frac=0),
}


# ----------------------------------------------------------------------------
# Capacitor array -> effective DAC weights
# ----------------------------------------------------------------------------
def draw_caps(units, sigma_u, rng):
    """A cap of k units = k unit caps in parallel, each N(1, sigma_u).
    Non-integer caps (the fractional bridge) get relative sigma sigma_u/sqrt(k)."""
    out = []
    for k in units:
        n = int(round(k))
        if abs(k - n) < 1e-9 and n >= 1:
            out.append(np.sum(1.0 + sigma_u * rng.standard_normal(n)))
        else:
            out.append(k * (1.0 + sigma_u / np.sqrt(k) * rng.standard_normal()))
    return np.array(out)


def effective_weights(msb, lsb, dummy, cb, cp_l, cp_m):
    """Exact charge-redistribution weights of a split array (all in Cu units).

    Node M (comparator) holds the MSB caps, Cp_M and one side of the bridge.
    Node L holds the LSB caps, the dummy, Cp_L and the other side of the bridge.
    Switching a bottom plate by dV moves node M by w * dV, with
        w_msb = m * (C_L + Cb) / D,   w_lsb = c * Cb / D,
        D = C_L * C_M + Cb * (C_L + C_M)
    where C_L = sum(LSB caps) + dummy + Cp_L and C_M = sum(MSB caps) + Cp_M.
    Returns weights (fractions of Vref, normalised to the input path) and the
    total cap seen at node M.
    """
    c_l = lsb.sum() + dummy + cp_l
    c_m = msb.sum() + cp_m
    d = c_l * c_m + cb * (c_l + c_m)
    w = np.concatenate([msb * (c_l + cb) / d, lsb * cb / d])
    # Bottom-plate sampling: the input is sampled onto every switchable cap
    # (dummy included), so the parasitics attenuate Vin and the DAC by the
    # same factor. Normalise so that Vin is compared against w * Vref directly.
    g = w.sum() + dummy * cb / d
    c_node = c_m + cb * c_l / (cb + c_l)
    return w / g, c_node


class Chip:
    """One fabricated die: fixed mismatch, fixed comparator offset."""

    def __init__(self, arch, sigma_u, rng, cu=CU, cmp_noise=CMP_NOISE,
                 cmp_offset_sigma=CMP_OFFSET_SIGMA,
                 cp_l=CP_L_UNITS, cp_m=CP_M_UNITS):
        a = ARCHS[arch]
        self.arch = arch
        self.rng = rng
        msb = draw_caps(a["msb"], sigma_u, rng)
        lsb = draw_caps(a["lsb"], sigma_u, rng)
        dummy = draw_caps([a["dummy"]], sigma_u, rng)[0] if a["dummy"] else 0.0
        cb = draw_caps([a["bridge"]], sigma_u, rng)[0]
        self.w, c_node = effective_weights(msb, lsb, dummy, cb, cp_l, cp_m)
        # design weights = the caps as drawn: no mismatch, no parasitics.
        # This is what an uncalibrated chip uses to build its output code.
        self.w_nom, _ = effective_weights(np.array(a["msb"], float),
                                          np.array(a["lsb"], float), float(a["dummy"]),
                                          a["bridge"], 0.0, 0.0)
        self.nbits_raw = len(self.w)
        self.ktc = np.sqrt(KT / (c_node * cu))
        self.cmp_noise = cmp_noise
        self.offset = cmp_offset_sigma * rng.standard_normal()

    def convert(self, vin):
        """Raw bit matrix (n_samples x n_cycles), MSB first."""
        vin = np.atleast_1d(np.asarray(vin, float)).ravel()
        vs = vin + self.ktc * self.rng.standard_normal(vin.shape)   # sampled
        acc = np.zeros_like(vs)
        bits = np.zeros((vs.size, self.nbits_raw), dtype=np.int8)
        for i, wi in enumerate(self.w):
            trial = acc + wi * VREF
            noise = self.cmp_noise * self.rng.standard_normal(vs.shape)
            keep = (vs + noise) > (trial + self.offset)
            bits[:, i] = keep
            acc = np.where(keep, trial, acc)
        return bits


# ----------------------------------------------------------------------------
# Calibration
# ----------------------------------------------------------------------------
def design_matrix(bits):
    """Bits plus a constant column (absorbs comparator offset)."""
    return np.hstack([bits.astype(float), np.ones((bits.shape[0], 1))])


def fit_least_squares(bits, v_true):
    w, *_ = np.linalg.lstsq(design_matrix(bits), v_true, rcond=None)
    return w                                   # last entry = offset term


def fit_lms(bits, v_true, mu=2.0**-6, epochs=1, w0=None):
    """Sample-by-sample LMS (stochastic gradient descent) with a KNOWN input.
    Works in LSB units so mu can be a power of two (a shift in hardware).
    Returns final weights and the RMS-error learning curve."""
    x = design_matrix(bits)
    y = v_true / LSB
    w = np.zeros(x.shape[1]) if w0 is None else w0.copy() / LSB
    curve = []
    for _ in range(epochs):
        for n in range(len(y)):
            e = y[n] - x[n] @ w
            w += mu * e * x[n]
            if n % 200 == 0:
                curve.append(abs(e))
    return w * LSB, np.array(curve)


def reconstruct(bits, w):
    return design_matrix(bits) @ w


def to_code(v, frac=OUT_FRAC):
    """Output word in units of LSB / 2**frac. Truncates (floor), like the
    hardware's arithmetic shift; the least-squares offset term already
    centres each code, so no rounding step is needed."""
    s = 2**frac
    return np.clip(np.floor(v / LSB * s + 1e-9), 0, 2**NBITS_OUT * s - 1).astype(int)


def nominal_w(chip):
    return np.append(chip.w_nom * VREF, 0.0)


# ----------------------------------------------------------------------------
# Metrics
# ----------------------------------------------------------------------------
def sine_test(n=4096, cycles=127, amp_frac=0.49):
    """Coherent sine: 'cycles' prime, so every sample hits a new phase."""
    t = np.arange(n)
    return VREF * (0.5 + amp_frac * np.sin(2 * np.pi * cycles * t / n)), cycles


def enob_from_codes(codes, sig_bin):
    x = codes - codes.mean()
    spec = np.abs(np.fft.rfft(x))**2
    p_sig = max(float(spec[sig_bin]), 1e-30)
    p_nd = max(float(spec[1:].sum() - spec[sig_bin]), 1e-30)
    sndr = 10 * np.log10(p_sig / p_nd)
    return (sndr - 1.76) / 6.02, sndr


def dnl_inl(codes, trim=4):
    """Code-density (histogram) test with a uniform ramp that over-ranges both
    ends. 'trim' codes at each end are dropped: they collect the clipped
    over-range samples (and comparator offset) and would skew the fit."""
    nc = 2**NBITS_OUT
    if codes.size and codes.max() >= nc:
        raise ValueError(f"dnl_inl expects {NBITS_OUT}-bit codes (< {nc}); pass frac=0 to to_code()")
    h = np.bincount(codes, minlength=nc)[trim:nc - trim].astype(float)
    h_mean = h.mean()
    if h_mean <= 0:
        raise ValueError("empty histogram inside trimmed code range")
    dnl = h / h_mean - 1
    inl = np.cumsum(dnl)
    inl -= np.linspace(inl[0], inl[-1], inl.size)   # end-point fit
    return dnl, inl


def train_inputs(n, rng):
    return VREF * rng.uniform(0.01, 0.99, n)


def evaluate_chip(chip, rng, n_train=4000):
    f = ARCHS[chip.arch]["out_frac"]
    vin, k = sine_test()
    bits = chip.convert(vin)
    enob_uncal, _ = enob_from_codes(to_code(reconstruct(bits, nominal_w(chip)), f), k)
    vt = train_inputs(n_train, rng)
    w_ls = fit_least_squares(chip.convert(vt), vt)
    bits2 = chip.convert(vin)                    # fresh noise for the test
    enob_cal, _ = enob_from_codes(to_code(reconstruct(bits2, w_ls), f), k)
    return enob_uncal, enob_cal, w_ls


# ----------------------------------------------------------------------------
# Studies
# ----------------------------------------------------------------------------
def study_sigma(n_chips, rng, sigmas=(0.25, 0.5, 1, 2, 3, 4, 6, 8)):
    rows = []
    for arch in ARCHS:
        for s in sigmas:
            res = np.array([evaluate_chip(Chip(arch, s / 100, rng), rng)[:2]
                            for _ in range(n_chips)])
            rows.append(dict(arch=arch, sigma_pct=s,
                             enob_uncal=np.median(res[:, 0]),
                             enob_cal=np.median(res[:, 1]),
                             enob_cal_p10=np.percentile(res[:, 1], 10)))
            print(f"{arch:9s} sigma_u={s:5.2f}%  ENOB uncal {rows[-1]['enob_uncal']:.2f}"
                  f"  cal {rows[-1]['enob_cal']:.2f} (p10 {rows[-1]['enob_cal_p10']:.2f})")
    return rows


def study_fixed_point(n_chips, rng, sigma=0.03, fracs=range(0, 9)):
    """Weights stored in LSB units with F fractional bits."""
    out = {f: [] for f in fracs}
    vin, k = sine_test()
    for _ in range(n_chips):
        chip = Chip("recommended", sigma, rng)
        vt = train_inputs(4000, rng)
        w = fit_least_squares(chip.convert(vt), vt) / LSB
        bits = chip.convert(vin)
        for f in fracs:
            wq = np.round(w * 2**f) / 2**f
            out[f].append(enob_from_codes(to_code(reconstruct(bits, wq * LSB)), k)[0])
    rows = [dict(frac_bits=f, enob=np.median(v)) for f, v in out.items()]
    for r in rows:
        print(f"fixed point: {r['frac_bits']} fractional bits -> ENOB {r['enob']:.2f}")
    return rows


def study_area(n_chips, rng, cus_ff=(0.25, 0.5, 1, 2, 5, 10, 20, 50),
               a_c=1.0, density=2.0):
    """Unit-cap size trade-off. sigma_u from Pelgrom: A_C / sqrt(area).
    a_c in %*um and density in fF/um^2 are ASSUMPTIONS - replace them with
    the values you extract from gpdk045 in Phase 1. Array area counts the
    switchable unit caps of one side only (no dummies, routing or spacing)."""
    units = {k: int(round(sum(ARCHS[k]["msb"]) + ARCHS[k]["bridge"] + sum(ARCHS[k]["lsb"])
                          + ARCHS[k]["dummy"])) for k in ("report", "recommended")}
    rows = []
    for arch, nu in units.items():
        for cu in cus_ff:
            area = cu / density
            s = a_c / np.sqrt(area) / 100
            res = np.array([evaluate_chip(Chip(arch, s, rng, cu=cu * 1e-15), rng)[:2]
                            for _ in range(n_chips)])
            rows.append(dict(arch=arch, cu_fF=cu, sigma_pct=100 * s,
                             array_area_um2=nu * area,
                             enob_uncal=np.median(res[:, 0]), enob_cal=np.median(res[:, 1])))
            print(f"{arch:11s} Cu={cu:5.2f} fF sigma_u={100*s:.2f}% area={nu*area:6.1f} um2"
                  f"  ENOB uncal {rows[-1]['enob_uncal']:.2f}  cal {rows[-1]['enob_cal']:.2f}")
    return rows


def write_csv(path, rows):
    keys = list(rows[0])
    with open(path, "w") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(f"{r[k]:.4g}" if isinstance(r[k], float) else str(r[k])
                              for k in keys) + "\n")


def export_fpga_vectors(outdir, rng, sigma=0.03, frac=4, n=2000):
    """Test vectors for the Verilog correction datapath (bit-exact check).
    weights.mem: one signed weight per line (hex, 16-bit two's complement,
    LSB units with 'frac' fractional bits), MSB weight first, offset last.
    vectors.txt: raw 12-bit code (hex) and expected 10-bit output (decimal)."""
    chip = Chip("recommended", sigma, rng)
    vt = train_inputs(4000, rng)
    w = fit_least_squares(chip.convert(vt), vt) / LSB
    wq = np.round(w * 2**frac).astype(int)
    if wq.min() < -(1 << 15) or wq.max() >= (1 << 15):
        raise ValueError(f"quantized weights [{wq.min()}, {wq.max()}] overflow signed 16-bit")
    with open(os.path.join(outdir, "weights.mem"), "w") as fh:
        for v in wq:
            fh.write(f"{v & 0xFFFF:04x}\n")
    bits = chip.convert(train_inputs(n, rng))
    acc = bits.astype(int) @ wq[:-1] + wq[-1]
    # hardware: arithmetic shift right (floor) to 10+OUT_FRAC bits, clip
    expected = np.clip(acc >> (frac - OUT_FRAC), 0, 2**(NBITS_OUT + OUT_FRAC) - 1)
    with open(os.path.join(outdir, "vectors.txt"), "w") as fh:
        for b, e in zip(bits, expected):
            raw = int("".join(str(x) for x in b), 2)
            fh.write(f"{raw:03x} {e}\n")
    print(f"FPGA vectors: {n} samples, {frac} fractional bits -> {outdir}")


def lms_fixed(raw_bits, target_q, frac=4, extra=8, mu_shift=6):
    """Bit-exact reference for rtl/sar_lms.v.
    Weights are held with (frac + extra) fractional bits of an LSB. For each
    sample: y = sum(b_i * W_i) + W_off; e = target * 2^extra - y;
    W_i += e >>> mu_shift where b_i = 1; W_off += e >>> mu_shift.
    No multipliers: bits are 0/1 and mu is a power of two."""
    n_w = raw_bits.shape[1]
    w = np.zeros(n_w + 1, dtype=np.int64)
    for b, t in zip(raw_bits.astype(np.int64), target_q.astype(np.int64)):
        y = int(b @ w[:-1] + w[-1])
        e = (int(t) << extra) - y
        step = e >> mu_shift                      # arithmetic shift = floor
        w[:-1] += b * step
        w[-1] += step
    return w


def export_lms_vectors(outdir, rng, sigma=0.03, frac=4, extra=8, mu_shift=6, n=30000):
    """lms_vectors.txt: raw 12-bit code (hex) and target input in units of
    LSB / 2^frac (decimal). lms_expected.txt: final weights (decimal) after
    running lms_fixed over all samples, for the bit-exact RTL check."""
    chip = Chip("recommended", sigma, rng)
    vt = train_inputs(n, rng)
    bits = chip.convert(vt)
    tq = np.floor(vt / LSB * 2**frac).astype(np.int64)
    with open(os.path.join(outdir, "lms_vectors.txt"), "w") as fh:
        for bb, t in zip(bits, tq):
            fh.write(f"{int(''.join(str(x) for x in bb), 2):03x} {t}\n")
    w = lms_fixed(bits, tq, frac=frac, extra=extra, mu_shift=mu_shift)
    with open(os.path.join(outdir, "lms_expected.txt"), "w") as fh:
        for v in w:
            fh.write(f"{v}\n")
    vin, k = sine_test()
    w_lsb = w / 2.0**(frac + extra) * LSB
    enob = enob_from_codes(to_code(reconstruct(chip.convert(vin), w_lsb)), k)[0]
    print(f"fixed-point LMS: {n} samples, ENOB with learned weights {enob:.2f}")


def plots(outdir, sig_rows, fx_rows, area_rows, rng):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("warning: matplotlib not installed; skipping PNG plots")
        return

    fig, ax = plt.subplots(figsize=(7, 4.2))
    for arch, col in (("report", "tab:gray"), ("compact_11cycle", "tab:orange"), ("recommended", "tab:blue")):
        r = [x for x in sig_rows if x["arch"] == arch]
        s = [x["sigma_pct"] for x in r]
        ax.plot(s, [x["enob_uncal"] for x in r], "--", color=col, label=f"{arch}, uncalibrated")
        ax.plot(s, [x["enob_cal"] for x in r], "-o", color=col, label=f"{arch}, LS-calibrated")
    ax.set_xscale("log"); ax.set_xlabel("unit-capacitor mismatch sigma (%)")
    ax.set_ylabel("ENOB (bits, median)"); ax.grid(alpha=.3); ax.legend(fontsize=8)
    ax.set_title("ENOB vs capacitor mismatch")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "enob_vs_sigma.png"), dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.2))
    for arch, col in (("report", "tab:gray"), ("recommended", "tab:blue")):
        r = [x for x in area_rows if x["arch"] == arch]
        a = [x["array_area_um2"] for x in r]
        ax.plot(a, [x["enob_uncal"] for x in r], "--", color=col, label=f"{arch}, uncalibrated")
        ax.plot(a, [x["enob_cal"] for x in r], "-o", color=col, label=f"{arch}, LS-calibrated")
    ax.set_xscale("log"); ax.set_xlabel("capacitor array area per side (um^2, placeholder Pelgrom constants)")
    ax.set_ylabel("ENOB (bits)"); ax.grid(alpha=.3); ax.legend(fontsize=8)
    ax.set_title("Area vs calibration trade-off (illustrative)")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "area_tradeoff.png"), dpi=150)
    plt.close(fig)

    # DNL/INL before and after for one chip at sigma_u = 3 %
    chip = Chip("recommended", 0.03, rng)
    ramp = np.linspace(-0.01 * VREF, 1.01 * VREF, 2**NBITS_OUT * 64)
    bits = chip.convert(ramp)
    vt = train_inputs(4000, rng)
    w_ls = fit_least_squares(chip.convert(vt), vt)
    fig, axs = plt.subplots(2, 2, figsize=(10, 5.5), sharex=True)
    for j, (name, w) in enumerate((("uncalibrated", nominal_w(chip)), ("calibrated", w_ls))):
        dnl, inl = dnl_inl(to_code(reconstruct(bits, w), frac=0))
        axs[0, j].plot(dnl, lw=.6); axs[0, j].set_title(f"DNL, {name} (pk {np.abs(dnl).max():.2f} LSB)")
        axs[1, j].plot(inl, lw=.6); axs[1, j].set_title(f"INL, {name} (pk {np.abs(inl).max():.2f} LSB)")
        axs[1, j].set_xlabel("code")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "dnl_inl_recommended_3pct.png"), dpi=150)
    plt.close(fig)

    # LMS learning curve
    vt = train_inputs(30000, rng)
    _, curve = fit_lms(chip.convert(vt), vt, mu=2.0**-6)
    fig, ax = plt.subplots(figsize=(7, 3.5))
    ax.semilogy(np.arange(curve.size) * 200, curve, lw=.8)
    ax.set_xlabel("training sample"); ax.set_ylabel("|error| (LSB)")
    ax.set_title("LMS convergence, mu = 2^-6"); ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "lms_convergence.png"), dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default="out")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    os.makedirs(a.out, exist_ok=True)
    n = 8 if a.quick else 30
    sig = study_sigma(n, rng); write_csv(os.path.join(a.out, "enob_vs_sigma.csv"), sig)
    fx = study_fixed_point(n, rng); write_csv(os.path.join(a.out, "fixed_point.csv"), fx)
    ar = study_area(n, rng); write_csv(os.path.join(a.out, "area_tradeoff.csv"), ar)
    export_fpga_vectors(a.out, rng)
    export_lms_vectors(a.out, rng)
    plots(a.out, sig, fx, ar, rng)


if __name__ == "__main__":
    main()
