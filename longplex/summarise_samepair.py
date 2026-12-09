#!/usr/bin/env python3
"""
summarise_samepair.py

Collapse a LongPlex same-end run's read_counts_summary.txt (one line per
demux row) into one line per sample, with the three pair types side by side.

    Sample   i5/i7   i5/i5 (_i5)   i7/i7 (_i7)   Total   % of input   %i5/i7

Usage:
    python3 summarise_samepair.py <run_output_dir>/run_log_<date>/read_counts_summary.txt [-o out.txt]
"""
import argparse, re, sys
from collections import OrderedDict

ap = argparse.ArgumentParser()
ap.add_argument("summary")
ap.add_argument("-o", "--out")
a = ap.parse_args()

rows, total_input = OrderedDict(), None
special = {}
for line in open(a.summary):
    # Sample  Reads  %  [extra columns...]; Reads may carry thousands commas
    m = re.match(r"^(\S+)\s+([\d,]+)\s+[\d.]+%", line)
    if m and not line.startswith("TOTAL"):
        name, n = m.group(1), int(m.group(2).replace(",", ""))
        if name.startswith("sample_"):
            special[name] = n
            continue
        base, kind = name, "i5/i7"
        if name.endswith("_i5"):
            base, kind = name[:-3], "i5/i5"
        elif name.endswith("_i7"):
            base, kind = name[:-3], "i7/i7"
        rows.setdefault(base, {"i5/i7": 0, "i5/i5": 0, "i7/i7": 0})[kind] += n
    m = re.match(r"^TOTAL (?:FILTERED|RAW) INPUT\s+([\d,]+)", line)
    if m:
        total_input = int(m.group(1).replace(",", ""))
if total_input is None:
    sys.exit("ERROR: no 'TOTAL RAW INPUT' / 'TOTAL FILTERED INPUT' line found")

out = open(a.out, "w") if a.out else sys.stdout
pct = lambda x, d: 100 * x / d if d else 0
hdr = f"{'Sample':<24}{'i5/i7':>10}{'i5/i5':>10}{'i7/i7':>10}{'Total':>11}{'% input':>9}{'% i5/i7':>9}"
print("=" * len(hdr), file=out)
print(" LongPlex same-end demux: reads per sample by pair type", file=out)
print(f" Source: {a.summary}", file=out)
print("=" * len(hdr), file=out)
print(hdr, file=out)
print("-" * len(hdr), file=out)
T = {"i5/i7": 0, "i5/i5": 0, "i7/i7": 0}
for s, c in rows.items():
    t = sum(c.values())
    for k in T: T[k] += c[k]
    print(f"{s:<24}{c['i5/i7']:>10,}{c['i5/i5']:>10,}{c['i7/i7']:>10,}{t:>11,}"
          f"{pct(t, total_input):>8.2f}%{pct(c['i5/i7'], t):>8.1f}%", file=out)
tt = sum(T.values())
print("-" * len(hdr), file=out)
print(f"{'TOTAL assigned':<24}{T['i5/i7']:>10,}{T['i5/i5']:>10,}{T['i7/i7']:>10,}{tt:>11,}"
      f"{pct(tt, total_input):>8.2f}%{pct(T['i5/i7'], tt):>8.1f}%", file=out)
for k, v in special.items():
    print(f"{k:<24}{'':>30}{v:>11,}{pct(v, total_input):>8.2f}%", file=out)
print(f"{'TOTAL INPUT':<24}{'':>30}{total_input:>11,}", file=out)
print("=" * len(hdr), file=out)
print(" Strict i5+i7 pairing alone would have assigned "
      f"{T['i5/i7']:,} reads ({pct(T['i5/i7'], total_input):.2f}% of input).", file=out)
