"""
make_mismatch_sets.py - per-chip capacitor mismatch values for Cadence.

Use this when the gpdk045 capacitor has no (or unrealistically small)
Monte Carlo mismatch, or when you want sigma as a variable you control.

In the schematic, draw each capacitor BANK of the recommended array as one
capacitor (analogLib 'cap' for the study, or the PDK cap with its multiplier)
and give it a value like
        32*cu*(1+dp_m32)
where dp_m32 is a design variable. Banks per side (P and N), 12-cycle design:
        m32 m16 m8 m4 m2 m1 - MSB array (on the comparator node)
        b2                - bridge (two unit caps)
        l32 l16 l8 l4 l2 l1 - LSB array
A bank of k unit caps gets relative sigma sigma_u / sqrt(k) (Pelgrom).

    python3 make_mismatch_sets.py --chips 20 --sigma 3 > mismatch_sets.csv

Then sweep.ocn runs Spectre once per row.
"""
import argparse
import numpy as np

BANKS = [("m32", 32), ("m16", 16), ("m8", 8), ("m4", 4), ("m2", 2), ("m1", 1), ("b2", 2),
         ("l32", 32), ("l16", 16), ("l8", 8), ("l4", 4), ("l2", 2), ("l1", 1)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chips", type=int, default=20)
    ap.add_argument("--sigma", type=float, default=3.0, help="unit-cap sigma, percent")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default=None, help="optional output CSV path (LF line endings)")
    a = ap.parse_args()
    if a.chips < 1:
        raise ValueError("--chips must be >= 1")
    if a.sigma < 0:
        raise ValueError("--sigma must be >= 0")
    rng = np.random.default_rng(a.seed)
    names = [f"d{side}_{b}" for side in "pn" for b, _ in BANKS]
    lines = ["chip," + ",".join(names)]
    for c in range(1, a.chips + 1):
        vals = [a.sigma / 100 / np.sqrt(k) * rng.standard_normal()
                for _side in "pn" for _b, k in BANKS]
        lines.append(f"{c}," + ",".join(f"{v:.6f}" for v in vals))
    text = "\n".join(lines) + "\n"
    if a.out:
        with open(a.out, "w", newline="\n") as fh:
            fh.write(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
