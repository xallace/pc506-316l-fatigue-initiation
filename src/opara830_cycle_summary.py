"""Per-cycle summary of the 316L strain-controlled fatigue data in constant_amplitude.zip and
variable_amplitude.zip (read straight from the zips, nothing is extracted).

Source: the *_peaks.txt / *_peak_values.txt file of every test (columns "cycle, strain in mm/mm,
stress in N/mm²"). These list every reversal for every cycle (labels 1, 1.5, 2, ...). The
*_hysteresis.txt files are not used here (thinned to every 10th/100th cycle after cycle 1000 in CA).

Definitions
- cycle N = the reversal labelled N plus the reversal labelled N + 0.5. This matches the hysteresis
  files (segment h starts at reversal h, so labels N and N + 0.5 together form loop N) and gives
  clean 100-cycle blocks in the VA tests. In the CA tests and in variable_0_1_1_trans_comp, reversal N
  is the tensile peak. In variable_0_1_1_trans_tension it is the compressive peak.
- eps_max/eps_min, sigma_max/sigma_min = larger/smaller of the two reversal values (strain in %,
  stress in MPa). eps_a = (eps_max - eps_min)/2, sigma_a = (sigma_max - sigma_min)/2,
  sigma_m = (sigma_max + sigma_min)/2. These are reversal-point values, not loop maxima: sigma_max is
  the stress at the tensile reversal.
- A cycle is written only when both reversals exist once, in sequence, with strains of opposite sign.
  At the first break in the label sequence (duplicate/missing label, same-sign pair) the file is cut
  off. Everything from there on is end-of-test data and is listed on stdout (unpaired last reversal,
  partial half-cycle after fracture, zero-stress points). Values are not corrected or filtered.

Usage: python -I opara830_cycle_summary.py [--dir <folder with the zips>] [--out <csv>]
"""
import argparse, csv, io, os, sys, zipfile

HEADER = ["file", "test_type", "cycle", "eps_max_pct", "eps_min_pct", "eps_a_pct",
          "sigma_max_MPa", "sigma_min_MPa", "sigma_a_MPa", "sigma_m_MPa"]
ZIPS = [("constant_amplitude.zip", "CA"), ("variable_amplitude.zip", "VA")]


def peak_files(z):
    names = [n for n in z.namelist() if n.endswith(("_peaks.txt", "_peak_values.txt"))]
    return sorted(names)


def read_rows(z, name):
    with z.open(name) as f:
        t = io.TextIOWrapper(f, encoding="latin-1", newline="")
        header = t.readline().rstrip("\r\n")
        rows = []
        for ln, line in enumerate(t, start=2):
            line = line.strip()
            if not line:
                continue
            c, e, s = line.split(",")
            rows.append((ln, float(c), float(e), float(s)))
    return header, rows


def summarise(rows):
    """Return (cycles, excluded_rows, reason)."""
    cycles, k, reason = [], 0, ""
    expect = 1.0
    while k < len(rows):
        a = rows[k]
        if a[1] != expect:
            reason = f"label {a[1]} at line {a[0]}, expected {expect}"
            break
        if k + 1 >= len(rows):
            reason = f"last reversal (label {a[1]}, line {a[0]}) has no partner"
            break
        b = rows[k + 1]
        if b[1] != expect + 0.5:
            reason = f"label {b[1]} at line {b[0]}, expected {expect + 0.5}"
            break
        if (a[2] > 0) == (b[2] > 0):
            reason = f"same-sign strain pair at lines {a[0]}/{b[0]}"
            break
        cycles.append((int(expect), max(a[2], b[2]), min(a[2], b[2]),
                       max(a[3], b[3]), min(a[3], b[3])))
        k += 2
        expect += 1.0
    return cycles, rows[k:], reason


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=here)
    ap.add_argument("--out", default=os.path.join(here, "opara830_cycle_summary.csv"))
    args = ap.parse_args()

    n_total = 0
    with open(args.out, "w", newline="", encoding="utf-8") as fo:
        w = csv.writer(fo, lineterminator="\n")
        w.writerow(HEADER)
        for zname, ttype in ZIPS:
            z = zipfile.ZipFile(os.path.join(args.dir, zname))
            for name in peak_files(z):
                header, rows = read_rows(z, name)
                cycles, excl, reason = summarise(rows)
                base = os.path.basename(name)
                sign_odd = 0
                for N, emax, emin, smax, smin in cycles:
                    if not (smax > 0 > smin):
                        sign_odd += 1
                    w.writerow([base, ttype, N,
                                "%.8f" % (emax * 100), "%.8f" % (emin * 100),
                                "%.8f" % ((emax - emin) * 50),
                                "%.5f" % smax, "%.5f" % smin,
                                "%.5f" % ((smax - smin) / 2), "%.5f" % ((smax + smin) / 2)])
                n_total += len(cycles)
                print(f"{ttype} {name}: header '{header}', {len(rows)} reversal rows -> "
                      f"{len(cycles)} cycles ({cycles[0][0]}..{cycles[-1][0]}); "
                      f"cycles without sigma_max > 0 > sigma_min: {sign_odd}")
                if excl:
                    print(f"   cut: {reason}; {len(excl)} row(s) not used:")
                    for ln, c, e, s in excl:
                        print(f"      line {ln}: cycle {c}, strain {e}, stress {s}")
    print(f"wrote {n_total} cycles to {args.out}")


if __name__ == "__main__":
    sys.exit(main())
