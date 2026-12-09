#!/usr/bin/env python3
"""
make_longplex_samepair_inputs.py

Expand a LongPlex run so every sample is demultiplexed as three minibar
samples, one per adapter pair type:

    <Sample_ID>      i5 ... RC(i7)   normal mixed-end fragment
    <Sample_ID>_i5   i5 ... RC(i5)   same-end fragment, i5 at both ends
    <Sample_ID>_i7   i7 ... RC(i7)   same-end fragment, i7 at both ends

All three rows use the sample's own well, so they stay unique-dual and
chimera-safe: a read whose two ends name different wells matches no row.

Writes three files, all fed unchanged into the existing ITS workflow
(generate_primer_setup.py -> filter_chopper_demux_minibar.py):

    <out>/<prefix>_samplesheet.csv           sample sheet, 3 rows per sample
    <out>/<prefix>_barcode.txt               cutadapt reference (index + tail)
    <out>/<prefix>_barcode_minibar.txt       minibar reference (tail only)

Barcode IDs: <Barcode>, <Barcode>_i5, <Barcode>_i7 (e.g. LP1_E02_i5).

Sequences are written 5'->3' as on the adapter, never reverse-complemented:
minibar and cutadapt_2pass.py reverse-complement the Rv side themselves.

Usage:
    python3 make_longplex_samepair_inputs.py <samplesheet.csv> <LongPlex_setN_96_barcode.txt> \
        -o <out_dir> [--prefix LongPlex_samepair]
"""
import argparse
import csv
import sys
from pathlib import Path

REF_COLS = ["Barcode", "FwIndex", "FwPrimer", "RvIndex", "RvPrimer"]


def load_reference(path: Path) -> dict:
    with path.open(newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        missing = set(REF_COLS) - set(rd.fieldnames or [])
        if missing:
            sys.exit(f"ERROR: {path} missing column(s): {', '.join(sorted(missing))}")
        ref = {}
        for row in rd:
            bc = row["Barcode"].strip()
            fi, fp = row["FwIndex"].strip().upper(), row["FwPrimer"].strip().upper()
            ri, rp = row["RvIndex"].strip().upper(), row["RvPrimer"].strip().upper()
            if not (fp.startswith(fi) and rp.startswith(ri)) or len(fp) <= len(fi) or len(rp) <= len(ri):
                sys.exit(f"ERROR: {path} row {bc}: FwPrimer/RvPrimer must be index + tail. "
                         "Use LongPlex_setN_96_barcode.txt, not the _minibar file.")
            ref[bc] = dict(i5=fi, i5_full=fp, i5_tail=fp[len(fi):],
                           i7=ri, i7_full=rp, i7_tail=rp[len(ri):])
    return ref


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("samplesheet", type=Path, help="original CSV: Client, Sample_ID, Barcode[, Comment]")
    ap.add_argument("barcode_ref", type=Path, help="LongPlex_setN_96_barcode.txt (index + tail)")
    ap.add_argument("-o", "--out-dir", type=Path, required=True)
    ap.add_argument("--prefix", default="LongPlex_samepair")
    args = ap.parse_args()

    ref = load_reference(args.barcode_ref)

    with args.samplesheet.open(newline="") as fh:
        rd = csv.DictReader(fh)
        fields = rd.fieldnames or []
        for c in ("Client", "Sample_ID", "Barcode"):
            if c not in fields:
                sys.exit(f"ERROR: {args.samplesheet} missing column {c}")
        samples = [r for r in rd if (r.get("Sample_ID") or "").strip()]

    bad = [r["Barcode"] for r in samples if r["Barcode"].strip() not in ref]
    if bad:
        sys.exit(f"ERROR: barcode(s) not in {args.barcode_ref}: {', '.join(bad)}")
    dup = {r["Barcode"].strip() for r in samples
           if sum(x["Barcode"].strip() == r["Barcode"].strip() for x in samples) > 1}
    if dup:
        sys.exit(f"ERROR: barcode(s) used by more than one sample: {', '.join(sorted(dup))}")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ss_out = args.out_dir / f"{args.prefix}_samplesheet.csv"
    ref_cut = args.out_dir / f"{args.prefix}_barcode.txt"
    ref_mb = args.out_dir / f"{args.prefix}_barcode_minibar.txt"

    # sample sheet: 3 rows per sample, same Client / Comment
    with ss_out.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        wr.writeheader()
        for r in samples:
            sid, bc = r["Sample_ID"].strip(), r["Barcode"].strip()
            for s_suf, b_suf in (("", ""), ("_i5", "_i5"), ("_i7", "_i7")):
                row = dict(r)
                row["Sample_ID"], row["Barcode"] = sid + s_suf, bc + b_suf
                wr.writerow(row)

    # references: only the barcodes this run uses
    used = [r["Barcode"].strip() for r in samples]
    with ref_cut.open("w", newline="") as fc, ref_mb.open("w", newline="") as fm:
        wc = csv.writer(fc, delimiter="\t", lineterminator="\n")
        wm = csv.writer(fm, delimiter="\t", lineterminator="\n")
        wc.writerow(REF_COLS + ["PairType"])
        wm.writerow(REF_COLS + ["PairType"])
        for bc in used:
            e = ref[bc]
            rows = [
                (bc,         "i5", "i7", "i5/i7"),
                (bc + "_i5", "i5", "i5", "i5/i5"),
                (bc + "_i7", "i7", "i7", "i7/i7"),
            ]
            for name, f, r, ptype in rows:
                # cutadapt: full construct (index + tail)
                wc.writerow([name, e[f], e[f + "_full"], e[r], e[r + "_full"], ptype])
                # minibar: index in *Index, tail only in *Primer
                wm.writerow([name, e[f], e[f + "_tail"], e[r], e[r + "_tail"], ptype])

    print(f"Samples: {len(samples)} -> {3 * len(samples)} demux rows")
    print(f"  {ss_out}\n  {ref_cut}\n  {ref_mb}")


if __name__ == "__main__":
    main()
