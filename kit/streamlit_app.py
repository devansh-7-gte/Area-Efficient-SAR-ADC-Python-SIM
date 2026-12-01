"""
streamlit_app.py - Interactive demo for the Area-Efficient Split-DAC SAR ADC.

Run locally:
    streamlit run kit/streamlit_app.py
"""

import io
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import streamlit as st
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
PY_DIR = os.path.join(HERE, "python")
OUT_DIR = os.path.join(PY_DIR, "out")
if PY_DIR not in sys.path:
    sys.path.insert(0, PY_DIR)

import sar_model as m
import analyze_codes as ac

st.set_page_config(
    page_title="Area-Efficient SAR ADC Demo",
    page_icon="⚡",
    layout="wide",
)


def make_sample_image(size: int = 160) -> np.ndarray:
    """Create a smooth grayscale test image (ramp + radial + resolution bars)
    that clearly exposes missing codes, DNL spikes, and banding."""
    y, x = np.mgrid[0:size, 0:size].astype(float) / (size - 1)
    # Smooth radial sphere + diagonal background ramp (rich tonal gradients)
    cx, cy = 0.55, 0.45
    r = np.sqrt((x - cx) ** 2 + (y - cy) ** 2)
    sphere = np.clip(1.0 - r / 0.36, 0.0, 1.0) ** 0.75
    bg = 0.12 + 0.76 * (0.65 * x + 0.35 * y)
    img = np.where(r < 0.36, 0.15 + 0.80 * sphere, bg)
    # Subtle sinusoidal ripple in bottom strip to highlight harmonic / step errors
    strip = y > 0.84
    ripple = 0.5 + 0.45 * np.sin(2.0 * np.pi * 6.0 * x) * (0.3 + 0.7 * x)
    img = np.where(strip, ripple, img)
    return np.clip(img, 0.02, 0.98)


def image_to_gray_float(uploaded_file, max_dim: int = 200) -> np.ndarray:
    im = Image.open(uploaded_file).convert("L")
    w, h = im.size
    scale = min(max_dim / max(w, h), 1.0)
    if scale < 1.0:
        im = im.resize((max(16, int(w * scale)), max(16, int(h * scale))), Image.Resampling.BILINEAR)
    arr = np.asarray(im, dtype=float) / 255.0
    # Keep slightly inside [0.02, 0.98] so end-clipping doesn't mask mid-scale errors
    return 0.02 + 0.96 * arr


def psnr_db(ref: np.ndarray, test: np.ndarray) -> float:
    mse = float(np.mean((ref - test) ** 2))
    if mse <= 1e-12:
        return 99.9
    return 10.0 * np.log10(1.0 / mse)


def format_weights_mem(w_lsb: np.ndarray, frac: int) -> str:
    wq = np.round(w_lsb * 2**frac).astype(int)
    return "\n".join(f"{v & 0xFFFF:04x}" for v in wq) + "\n"


def simulate_die(arch, sigma_pct, cu_ff, cp_l, cp_m, cmp_noise_mv, cmp_offset_mv,
                 seed, cal_method, frac_bits, n_train):
    rng = np.random.default_rng(seed)
    chip = m.Chip(
        arch=arch,
        sigma_u=sigma_pct / 100.0,
        rng=rng,
        cu=cu_ff * 1e-15,
        cmp_noise=cmp_noise_mv * 1e-3,
        cmp_offset_sigma=cmp_offset_mv * 1e-3,
        cp_l=cp_l,
        cp_m=cp_m,
    )
    vt = m.train_inputs(n_train, rng)
    train_bits = chip.convert(vt)
    if cal_method == "Least Squares":
        w_cal = m.fit_least_squares(train_bits, vt)
    else:
        tq = np.floor(vt / m.LSB * 2**frac_bits).astype(np.int64)
        w_fx = m.lms_fixed(train_bits, tq, frac=frac_bits, extra=8, mu_shift=6)
        w_cal = w_fx / 2.0**(frac_bits + 8) * m.LSB

    # Quantize learned weights to fixed-point FRAC bits (matching sar_cal.v)
    w_cal_q = (np.round((w_cal / m.LSB) * 2**frac_bits) / 2**frac_bits) * m.LSB
    w_nom = m.nominal_w(chip)
    return chip, w_nom, w_cal, w_cal_q, rng


# ---------------------------------------------------------------------------
# Sidebar
# ---------------------------------------------------------------------------
st.sidebar.title("SAR ADC Configuration")

preset = st.sidebar.radio(
    "Quick Presets",
    [
        "Custom",
        "Errored Binary ('report' @ 5% mismatch)",
        "Area-Efficient 11-cyc ('compact_11cycle' @ 5%)",
        "Recommended 12-cyc ('recommended' @ 5%)",
    ],
    index=1,
)

if preset == "Errored Binary ('report' @ 5% mismatch)":
    def_arch, def_sig, def_seed = "report", 5.0, 3
elif preset == "Area-Efficient 11-cyc ('compact_11cycle' @ 5%)":
    def_arch, def_sig, def_seed = "compact_11cycle", 5.0, 3
elif preset == "Recommended 12-cyc ('recommended' @ 5%)":
    def_arch, def_sig, def_seed = "recommended", 5.0, 3
else:
    def_arch, def_sig, def_seed = "recommended", 3.0, 1

arch_names = list(m.ARCHS.keys())
arch = st.sidebar.selectbox("Architecture", arch_names, index=arch_names.index(def_arch))
cfg = m.ARCHS[arch]
total_cu = sum(cfg["msb"]) + cfg["bridge"] + sum(cfg["lsb"]) + cfg["dummy"]
st.sidebar.caption(
    f"Cycles: **{len(cfg['msb']) + len(cfg['lsb'])}** | "
    f"Area: **{total_cu:.1f} Cu/side** (vs 1024 Cu binary) | "
    f"`OUT_FRAC={cfg['out_frac']}`"
)

sigma_pct = st.sidebar.slider("Unit-Cap Mismatch sigma_u (%)", 0.25, 10.0, float(def_sig), 0.25)
cu_ff = st.sidebar.slider("Unit Capacitance Cu (fF)", 0.5, 20.0, 5.0, 0.5)
cp_l = st.sidebar.slider("LSB Node Parasitic Cp_L (Cu)", 0.0, 2.0, 0.5, 0.1)
cp_m = st.sidebar.slider("Comparator Node Parasitic Cp_M (Cu)", 0.0, 3.0, 1.0, 0.1)
cmp_noise_mv = st.sidebar.slider("Comparator Noise (mV rms)", 0.0, 1.0, 0.15, 0.05)
cmp_offset_mv = st.sidebar.slider("Comparator Offset Sigma (mV)", 0.0, 10.0, 3.0, 0.5)
seed = st.sidebar.number_input("Die Seed", min_value=0, max_value=9999, value=int(def_seed), step=1)

st.sidebar.divider()
cal_method = st.sidebar.radio("Calibration Method", ["Least Squares", "Hardware LMS (mu=2^-6)"])
frac_bits = st.sidebar.slider("Fixed-Point Weight FRAC Bits", 1, 8, 4, 1)
n_train = 30000 if cal_method.startswith("Hardware") else 4000

chip, w_nom, w_cal_fp, w_cal, rng = simulate_die(
    arch, sigma_pct, cu_ff, cp_l, cp_m, cmp_noise_mv, cmp_offset_mv,
    int(seed), cal_method, frac_bits, n_train,
)
out_frac = cfg["out_frac"]

# ---------------------------------------------------------------------------
# Header
# ---------------------------------------------------------------------------
st.title("Area-Efficient Split-DAC SAR ADC — Live Calibration Demo")
st.markdown(
    "Demonstrates how **capacitor mismatch** and **parasitics** degrade a compact split-capacitor SAR ADC, "
    "why pure binary arrays (`report`) suffer **unrecoverable missing codes**, and how **redundancy + digital calibration** "
    "(`recommended`, `compact_11cycle`) restores 10-bit linearity with **8x–16x smaller capacitor area**."
)

tab1, tab2, tab3, tab4 = st.tabs([
    "1. Sample Errored Image Demo",
    "2. DNL / INL & FFT Diagnostics",
    "3. Area vs. Mismatch Trade-off",
    "4. Cadence CSV Analyzer",
])

# ---------------------------------------------------------------------------
# TAB 1: Sample Errored Image
# ---------------------------------------------------------------------------
with tab1:
    st.subheader("Visualizing ADC Distortion on an Image")
    st.write(
        "Every pixel is normalized to `[0, VREF]`, converted into raw bits by the mismatched split-DAC `Chip`, "
        "and reconstructed with **nominal binary/design weights (uncalibrated)** vs. **calibrated fixed-point weights**."
    )

    col_up, col_amp = st.columns([2, 1])
    with col_up:
        uploaded_img = st.file_uploader(
            "Optional: upload your own image (PNG/JPG) — otherwise uses the built-in test pattern",
            type=["png", "jpg", "jpeg"],
        )
    with col_amp:
        err_gain = st.slider("Error Map Amplification", 1, 30, 12)

    img_true = image_to_gray_float(uploaded_img) if uploaded_img else make_sample_image(160)
    flat_vin = img_true.ravel() * m.VREF
    img_bits = chip.convert(flat_vin)

    # Uncalibrated vs Calibrated reconstruction
    scale_code = float(2**(m.NBITS_OUT + out_frac))
    code_uncal = m.to_code(m.reconstruct(img_bits, w_nom), frac=out_frac)
    code_cal = m.to_code(m.reconstruct(img_bits, w_cal), frac=out_frac)

    img_uncal = np.clip(code_uncal / scale_code, 0.0, 1.0).reshape(img_true.shape)
    img_cal = np.clip(code_cal / scale_code, 0.0, 1.0).reshape(img_true.shape)

    err_uncal = np.abs(img_uncal - img_true)
    err_cal = np.abs(img_cal - img_true)

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Uncalibrated PSNR", f"{psnr_db(img_true, img_uncal):.2f} dB")
    c2.metric("Calibrated PSNR", f"{psnr_db(img_true, img_cal):.2f} dB",
              delta=f"{psnr_db(img_true, img_cal) - psnr_db(img_true, img_uncal):+.2f} dB")
    c3.metric("Uncalibrated Max Err", f"{err_uncal.max() * 1024:.1f} LSB")
    c4.metric("Calibrated Max Err", f"{err_cal.max() * 1024:.1f} LSB")

    fig, axes = plt.subplots(2, 3, figsize=(11, 6.8))
    axes[0, 0].imshow(img_true, cmap="gray", vmin=0, vmax=1)
    axes[0, 0].set_title("Ideal Input Image")
    axes[0, 1].imshow(img_uncal, cmap="gray", vmin=0, vmax=1)
    axes[0, 1].set_title(f"Uncalibrated ({arch}, sigma={sigma_pct:.1f}%)")
    axes[0, 2].imshow(img_cal, cmap="gray", vmin=0, vmax=1)
    axes[0, 2].set_title(f"Calibrated ({cal_method})")

    axes[1, 0].axis("off")
    axes[1, 0].text(
        0.05, 0.5,
        f"Architecture: {arch}\n"
        f"Array area: {total_cu:.1f} Cu / side\n"
        f"Weight frac bits: {frac_bits}\n\n"
        + ("Note: 'report' has no redundancy,\nso mismatch creates permanent\nmissing-code bands even after\ncalibration!"
           if arch == "report" else
           "Redundant weights allow digital\ncalibration to remove capacitor\nmismatch & comparator offset."),
        fontsize=10, va="center",
        bbox=dict(boxstyle="round,pad=0.6", facecolor="#f4f6f9", edgecolor="#cbd5e1"),
    )
    im1 = axes[1, 1].imshow(np.clip(err_uncal * err_gain, 0, 1), cmap="inferno", vmin=0, vmax=1)
    axes[1, 1].set_title(f"|Uncalibrated Error| x{err_gain}")
    im2 = axes[1, 2].imshow(np.clip(err_cal * err_gain, 0, 1), cmap="inferno", vmin=0, vmax=1)
    axes[1, 2].set_title(f"|Calibrated Error| x{err_gain}")

    for r in range(2):
        for c in range(3):
            if not (r == 1 and c == 0):
                axes[r, c].set_xticks([])
                axes[r, c].set_yticks([])
    fig.tight_layout()
    st.pyplot(fig)
    plt.close(fig)

# ---------------------------------------------------------------------------
# TAB 2: DNL / INL & Coherent FFT
# ---------------------------------------------------------------------------
with tab2:
    st.subheader("Coherent Sine FFT & Ramp Code-Density (DNL / INL)")
    vin_sine, sig_bin = m.sine_test(n=4096, cycles=127)
    bits_sine = chip.convert(vin_sine)

    c_sine_0 = m.to_code(m.reconstruct(bits_sine, w_nom), frac=out_frac)
    c_sine_1 = m.to_code(m.reconstruct(bits_sine, w_cal), frac=out_frac)
    e0, s0 = m.enob_from_codes(c_sine_0, sig_bin)
    e1, s1 = m.enob_from_codes(c_sine_1, sig_bin)

    ramp = np.linspace(-0.01 * m.VREF, 1.01 * m.VREF, 2**m.NBITS_OUT * 32)
    bits_ramp = chip.convert(ramp)
    dnl0, inl0 = m.dnl_inl(m.to_code(m.reconstruct(bits_ramp, w_nom), frac=0))
    dnl1, inl1 = m.dnl_inl(m.to_code(m.reconstruct(bits_ramp, w_cal), frac=0))

    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Uncalibrated ENOB", f"{e0:.2f} bits", f"{s0:.1f} dB SNDR")
    m2.metric("Calibrated ENOB", f"{e1:.2f} bits", f"{e1 - e0:+.2f} bits")
    m3.metric("Calibrated Peak |DNL|", f"{np.abs(dnl1).max():.2f} LSB",
              f"from {np.abs(dnl0).max():.2f} LSB", delta_color="inverse")
    m4.metric("Calibrated Peak |INL|", f"{np.abs(inl1).max():.2f} LSB",
              f"from {np.abs(inl0).max():.2f} LSB", delta_color="inverse")

    fig, axs = plt.subplots(3, 2, figsize=(11, 8))
    for j, (name, cs, dnl, inl) in enumerate([
        ("Uncalibrated", c_sine_0, dnl0, inl0),
        (f"Calibrated ({cal_method})", c_sine_1, dnl1, inl1),
    ]):
        x = cs.astype(float) - cs.mean()
        sp = np.abs(np.fft.rfft(x))**2
        sp_db = 10.0 * np.log10(np.maximum(sp / max(float(sp.max()), 1e-30), 1e-20))
        axs[0, j].plot(np.arange(sp.size) / len(cs), sp_db, lw=0.7)
        axs[0, j].set_title(f"FFT Spectrum — {name}")
        axs[0, j].set_xlabel("f / fs")
        axs[0, j].set_ylabel("dBFS")
        axs[0, j].set_ylim(-120, 5)
        axs[0, j].grid(alpha=0.3)

        axs[1, j].plot(dnl, lw=0.6)
        axs[1, j].set_title(f"DNL — {name} (pk {np.abs(dnl).max():.2f} LSB)")
        axs[1, j].set_ylabel("LSB")
        axs[1, j].grid(alpha=0.3)

        axs[2, j].plot(inl, lw=0.6)
        axs[2, j].set_title(f"INL — {name} (pk {np.abs(inl).max():.2f} LSB)")
        axs[2, j].set_xlabel("10-bit Output Code")
        axs[2, j].set_ylabel("LSB")
        axs[2, j].grid(alpha=0.3)

    fig.tight_layout()
    st.pyplot(fig)
    plt.close(fig)

    with st.expander("Bit Weights & Hardware `weights.mem` Export"):
        rows = []
        for i in range(chip.nbits_raw):
            dw = w_nom[i] / m.LSB
            lw = w_cal[i] / m.LSB
            err_pct = 100.0 * (lw / dw - 1.0)
            rows.append({
                "Cycle (MSB=0)": i,
                "Design Weight (LSB)": round(dw, 3),
                "Learned Quantized (LSB)": round(lw, 3),
                "Recovered Error (%)": round(err_pct, 2),
            })
        st.dataframe(rows, width="stretch")
        st.write(f"**Learned Offset Term:** `{w_cal[-1] / m.LSB:+.3f} LSB` (true die offset: `{-chip.offset / m.LSB:+.3f} LSB`)")
        mem_text = format_weights_mem(w_cal / m.LSB, frac_bits)
        st.download_button(
            "Download calibrated weights.mem",
            data=mem_text,
            file_name="weights.mem",
            mime="text/plain",
        )

# ---------------------------------------------------------------------------
# TAB 3: Area vs Mismatch Trade-off (Precomputed Phase 1 Studies)
# ---------------------------------------------------------------------------
with tab3:
    st.subheader("Phase 1 Monte Carlo Studies (`python/out/*.csv`)")
    col_a, col_b = st.columns(2)

    p_sig = os.path.join(OUT_DIR, "enob_vs_sigma.png")
    p_area = os.path.join(OUT_DIR, "area_tradeoff.png")
    p_dnl = os.path.join(OUT_DIR, "dnl_inl_recommended_3pct.png")
    p_lms = os.path.join(OUT_DIR, "lms_convergence.png")

    if os.path.exists(p_sig):
        col_a.image(p_sig, caption="ENOB vs. Unit-Capacitor Mismatch (enob_vs_sigma.png)")
    if os.path.exists(p_area):
        col_b.image(p_area, caption="Array Area vs. Calibration Trade-off (area_tradeoff.png)")

    col_c, col_d = st.columns(2)
    if os.path.exists(p_dnl):
        col_c.image(p_dnl, caption="Reference DNL/INL at 3% Mismatch (dnl_inl_recommended_3pct.png)")
    if os.path.exists(p_lms):
        col_d.image(p_lms, caption="Hardware LMS Convergence (lms_convergence.png)")

    fx_csv = os.path.join(OUT_DIR, "fixed_point.csv")
    if os.path.exists(fx_csv):
        st.markdown("**Fixed-Point Weight Resolution Sweep (`fixed_point.csv`):**")
        d_fx = np.genfromtxt(fx_csv, delimiter=",", names=True)
        st.dataframe(
            [{"frac_bits": int(r["frac_bits"]), "ENOB": float(r["enob"])} for r in d_fx],
            width="stretch",
        )

# ---------------------------------------------------------------------------
# TAB 4: Cadence CSV Analyzer
# ---------------------------------------------------------------------------
with tab4:
    st.subheader("Analyze Spectre / `sar_logic.va` Logs (`vin,code` CSV)")
    st.write(
        "Runs the exact calibration & metrics pipeline from `analyze_codes.py` on differential (`[-Vref, +Vref]`) "
        "or single-ended (`[0, Vref]`) conversion logs."
    )

    use_sample_csv = st.checkbox("Use built-in synthetic errored Cadence log (differential 12-cycle, 4% mismatch)", value=True)
    up_ramp = st.file_uploader("Upload Ramp CSV (`adc_codes.csv`)", type=["csv"], disabled=use_sample_csv)
    up_sine = st.file_uploader("Upload Coherent Sine CSV (`adc_codes.csv`)", type=["csv"], disabled=use_sample_csv)

    col_x, col_y, col_z = st.columns(3)
    csv_arch = col_x.selectbox("Log Architecture", arch_names, index=arch_names.index("recommended"))
    csv_cycles = col_y.number_input("Sine Cycles (M)", min_value=1, max_value=2047, value=31, step=1)
    csv_vref = col_z.number_input("VREF (V)", min_value=0.1, max_value=5.0, value=1.0, step=0.1)

    if use_sample_csv:
        rng_demo = np.random.default_rng(17)
        c_demo = m.Chip(csv_arch, 0.04, rng_demo)
        v_r = np.linspace(-1.01 * csv_vref, 1.01 * csv_vref, 2**10 * 16)
        b_r = c_demo.convert((v_r / csv_vref + 1.0) / 2.0 * m.VREF)
        v_s_se, _ = m.sine_test(n=1024, cycles=int(csv_cycles))
        v_s = 2.0 * (v_s_se / m.VREF - 0.5) * csv_vref
        b_s = c_demo.convert((v_s / csv_vref + 1.0) / 2.0 * m.VREF)
    elif up_ramp is not None and up_sine is not None:
        nb_csv = len(m.ARCHS[csv_arch]["msb"]) + len(m.ARCHS[csv_arch]["lsb"])
        d_r = np.genfromtxt(io.BytesIO(up_ramp.getvalue()), delimiter=",", names=True)
        d_s = np.genfromtxt(io.BytesIO(up_sine.getvalue()), delimiter=",", names=True)
        v_r = np.atleast_1d(d_r["vin"]).astype(float)
        c_r = np.atleast_1d(d_r["code"]).astype(int)
        b_r = ((c_r[:, None] >> np.arange(nb_csv - 1, -1, -1)) & 1).astype(np.int8)
        v_s = np.atleast_1d(d_s["vin"]).astype(float)
        c_s = np.atleast_1d(d_s["code"]).astype(int)
        b_s = ((c_s[:, None] >> np.arange(nb_csv - 1, -1, -1)) & 1).astype(np.int8)
    else:
        v_r = None

    if v_r is not None:
        mode, vmin, vmax, lsb = ac.resolve_scale("auto", v_r, v_s, csv_vref)
        fs = vmax - vmin
        w_des_csv = ac.design_weights(csv_arch, mode, csv_vref)
        keep = (v_r > vmin + 0.005 * fs) & (v_r < vmax - 0.005 * fs)
        if keep.sum() < max(10, b_r.shape[1] + 1):
            keep = np.ones_like(v_r, dtype=bool)
        w_ls_csv = m.fit_least_squares(b_r[keep], v_r[keep])

        of = m.ARCHS[csv_arch]["out_frac"]
        e0_c, s0_c = m.enob_from_codes(ac.to_code_fs(m.reconstruct(b_s, w_des_csv), vmin, lsb, of), int(csv_cycles))
        e1_c, s1_c = m.enob_from_codes(ac.to_code_fs(m.reconstruct(b_s, w_ls_csv), vmin, lsb, of), int(csv_cycles))

        st.info(f"Detected mode: **{mode}** (`[{vmin:+.2f}, {vmax:+.2f}] V`), sine samples: **{len(v_s)}**")
        ca, cb = st.columns(2)
        ca.metric("Uncalibrated ENOB", f"{e0_c:.2f} bits", f"{s0_c:.2f} dB SNDR")
        cb.metric("Calibrated ENOB", f"{e1_c:.2f} bits", f"{e1_c - e0_c:+.2f} bits")

        w_hw_csv = w_ls_csv.copy()
        w_hw_csv[-1] -= vmin
        st.download_button(
            "Download weights.mem from Log",
            data=format_weights_mem(w_hw_csv / lsb, frac_bits),
            file_name="weights_from_log.mem",
            mime="text/plain",
        )
