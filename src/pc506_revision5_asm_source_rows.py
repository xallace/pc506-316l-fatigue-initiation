"""
PC-506 Revision-5, Point 4: source record for the ASM Table 6.5 comparator (annealed 304 SS).

Writes results/asm_table65_source_rows.csv (the 9 two-step rows and both CA anchors exactly as the code uses
them) and results/asm_table65_source_check_rev5.json (what was checked, against what, with which result).

The comparator values are read from the code itself (table65 literal in
src/pc506_316l_v3_blind_validation.py::run_asm_table65_benchmark and the anchor constants of
src/pc506_revision4_asm304.py), so the CSV cannot drift from what was simulated.

Verification against the official chapter PDF (DOI 10.31399/asm.tb.fdsm.t69870123, p. 150):
  python src/pc506_revision5_asm_source_rows.py --pdf-values <file.json>
  with <file.json> = {"checked_on": "YYYY-MM-DD", "checked_by": "...", "page": 150, "pdf_page": 28,
                      "delta_eps1_pct": 4.25,
                      "rows": {"1": {"n1": 10, "delta_eps2_pct": 0.84, "n2": 9461}, ...},
                      "anchors": {"4.25": 100, "0.84": 15000},
                      "failure_criterion": "...", "table_source": "..."}
  (values read off the PDF by a person; the PDF itself is not committed; data/asm_table65_pdf_values.json is the
  record used in Revision-5). Every value is then compared with the code value and the result is written to the
  CSV column source_check and to the JSON.
Without --pdf-values the script records the access check of Revision-5 (no PDF access, see ACCESS_CHECK).
"""

import argparse
import ast
import csv
import json
import os
import sys

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SRC_DIR)
RES_DIR = os.path.join(REPO_DIR, "results")
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import pc506_revision4_asm304 as a4  # noqa: E402

V3_FILE = os.path.join(SRC_DIR, "pc506_316l_v3_blind_validation.py")
CSV_OUT = os.path.join(RES_DIR, "asm_table65_source_rows.csv")
JSON_OUT = os.path.join(RES_DIR, "asm_table65_source_check_rev5.json")
CITATION = a4.CITATION
PDF_URL = "https://dl.asminternational.org/handbooks/monograph/chapter-pdf/563465/t69870123.pdf"
ENDPOINT_CODE = ("cycles to specimen failure under total-strain control (Table 6.5 endpoint); the simulated "
                 "quantity is the grain-level energy-threshold crossing N_g,th (KM rank 24 of 48), a different endpoint")
ACCESS_CHECK = {
    "date": "2026-12-06",
    "official_pdf": PDF_URL,
    "direct_download": "HTTP 403",
    "browser": "dl.asminternational.org chapter page for DOI 10.31399/asm.tb.fdsm.t69870123 (book 'Fatigue and "
               "Durability of Structural Materials', Manson & Halford, 2006, Ch. 6, pp. 123-156): 'You do not "
               "currently have access to this chapter. Sign in'; the PDF link returns the same sign-in page",
    "other_sources_checked": [
        "NASA TM-87325 (Manson & Halford, Re-examination of cumulative fatigue damage analysis, 1986; NTRS "
        "19860018208, public): the text layer of the NTRS scan contains none of "
        "'304', 'stainless', '4.25', '0.84', '9461', '15000'",
    ],
    "result": "not verified: neither the official chapter PDF nor an original test record was accessible, so the "
              "9 rows, the two CA anchors and the failure criterion are still the values transcribed into the code "
              "at commit 9aca944",
}


def code_rows():
    with open(V3_FILE, encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "table65" for t in node.targets):
            rows = ast.literal_eval(node.value)
            return [{"test": t, "n1": n1, "delta_eps2_pct": de2, "n2": n2} for t, n1, de2, n2 in rows]
    raise KeyError("table65")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdf-values", help="JSON with the values read off the official PDF (see module docstring)")
    args = ap.parse_args()
    rows = code_rows()
    anchors = {"4.25": a4.N1_CA_EXP, "0.84": a4.N2_CA_EXP_084}
    record = {"script": "src/pc506_revision5_asm_source_rows.py", "citation": CITATION,
              "code_values": {"rows": rows, "anchors": anchors, "delta_eps1_pct": a4.EPS1_PCT,
                              "endpoint_as_used": ENDPOINT_CODE},
              "access_check": ACCESS_CHECK}
    per_row_status = {r["test"]: "not verified against the official PDF (no access on 2026-12-06, see "
                                 "results/asm_table65_source_check_rev5.json); values as used by the code since 9aca944"
                      for r in rows}
    if args.pdf_values:
        with open(args.pdf_values, encoding="utf-8") as f:
            pv = json.load(f)
        if set(pv["rows"]) != {str(r["test"]) for r in rows}:
            sys.exit(f"--pdf-values must list exactly the tests {[r['test'] for r in rows]}")
        mism = []
        if float(pv["delta_eps1_pct"]) != a4.EPS1_PCT:
            mism.append({"field": "delta_eps1_pct", "code": a4.EPS1_PCT, "pdf": pv["delta_eps1_pct"]})
        for r in rows:
            p = pv["rows"][str(r["test"])]
            for key in ("n1", "delta_eps2_pct", "n2"):
                if float(p[key]) != float(r[key]):
                    mism.append({"test": r["test"], "field": key, "code": r[key], "pdf": p[key]})
        for k, v in anchors.items():
            if float(pv["anchors"][k]) != float(v):
                mism.append({"anchor": k, "code": v, "pdf": pv["anchors"][k]})
        where = (f"official ASM Ch. 6 PDF, p. {pv['page']} (PDF page {pv['pdf_page']}), read by {pv['checked_by']} "
                 f"on {pv['checked_on']}")
        for r in rows:
            bad = [m for m in mism if m.get("test") == r["test"] or "test" not in m]
            per_row_status[r["test"]] = (f"verified against the {where}: " +
                                         ("identical to the code values" if not bad else "MISMATCH " + json.dumps(bad)))
        record["pdf_check"] = {"values_read": pv, "compared_with": "code values (table65 literal and anchor constants)",
                               "mismatches": mism, "all_identical": not mism}
        record["access_check"] = dict(ACCESS_CHECK, result=(
            "automated download by Claude not possible (HTTP 403 / sign-in page); the values were read off the "
            f"official PDF by {pv['checked_by']} on {pv['checked_on']} and compared automatically, see pdf_check"))
    with open(CSV_OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["test", "n1", "delta_eps1_pct", "delta_eps2_pct", "n2_exp_failure", "N1_CA_exp", "N2_CA_exp",
                    "source_citation", "endpoint", "source_check"])
        for r in rows:
            w.writerow([r["test"], r["n1"], a4.EPS1_PCT, r["delta_eps2_pct"], r["n2"], int(a4.N1_CA_EXP),
                        int(a4.N2_CA_EXP_084) if r["delta_eps2_pct"] == 0.84 else "", CITATION, ENDPOINT_CODE,
                        per_row_status[r["test"]]])
    with open(JSON_OUT, "w", encoding="utf-8") as f:
        json.dump(record, f, indent=2)
    print("rows:", len(rows), "| pdf check:", record.get("pdf_check", {}).get("all_identical", "not done"))


if __name__ == "__main__":
    main()
