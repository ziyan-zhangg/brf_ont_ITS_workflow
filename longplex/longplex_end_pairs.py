#!/usr/bin/env python3
"""
longplex_end_pairs.py — count LongPlex adapter pair types per read (i5/i7, i5/i5, i7/i7).

For each read, both ends are examined independently:
  start window  = first W bp of the read, as written
  end window    = reverse complement of the last W bp
so that the adapter at either end reads 5'->3' "as written" in its window.

At each end:
  1. End TYPE is called from the constant tail (Nextera + ME) that follows the
     index: the i5 tail and i7 tail differ in their Nextera block, so whichever
     aligns better (by a margin) decides i5 vs i7.
  2. The WELL is called from the 10 bp index immediately 5' of the tail, against
     the 96 indices of that type (edit distance, with a margin rule).

Reads are then classified by pair type and by whether the two wells agree.
Expected pair shares under independent ends (2pq, p^2, q^2) are reported
alongside the observed ones, using p estimated from the same reads.

Barcode reference: the LongPlex_set*_96_barcode.txt file (columns Barcode,
FwIndex, FwPrimer, RvIndex, RvPrimer; Fw = i5, Rv = i7; *Primer = index+tail).

Uses edlib if installed (fast); otherwise a pure-Python aligner (use -n to
keep the run short).
"""
import argparse, csv, gzip, sys, time
from collections import Counter, defaultdict

try:
    import edlib
    HAVE_EDLIB = True
except ImportError:
    HAVE_EDLIB = False

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s): return s.translate(COMP)[::-1]

# ---------- infix (semi-global) alignment: pattern anywhere inside text ----------
def infix(pattern, text, k):
    """Return (edit_distance, start, end) of best match of pattern inside text,
    or (None, None, None) if no match within k edits. end is exclusive."""
    if HAVE_EDLIB:
        r = edlib.align(pattern, text, mode="HW", task="locations", k=k)
        d = r["editDistance"]
        if d < 0:
            return None, None, None
        s, e = r["locations"][0]
        return d, s, e + 1
    # pure-python fallback: DP with free start/end in text
    m, n = len(pattern), len(text)
    prev = [0] * (n + 1)                      # free start
    start_prev = list(range(n + 1))
    for i in range(1, m + 1):
        cur = [i] + [0] * n
        start_cur = [0] * (n + 1)
        pc = pattern[i - 1]
        for j in range(1, n + 1):
            sub = prev[j - 1] + (pc != text[j - 1])
            dele = prev[j] + 1
            ins = cur[j - 1] + 1
            if sub <= dele and sub <= ins:
                cur[j], start_cur[j] = sub, start_prev[j - 1]
            elif dele <= ins:
                cur[j], start_cur[j] = dele, start_prev[j]
            else:
                cur[j], start_cur[j] = ins, start_cur[j - 1]
        prev, start_prev = cur, start_cur
    best = min(range(n + 1), key=lambda j: prev[j])
    d = prev[best]
    if d > k:
        return None, None, None
    return d, start_prev[best], best

# ---------- reference ----------
def load_reference(path):
    i5, i7 = {}, {}
    tail5 = tail7 = None
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            name = row.get("Well") or row["Barcode"]
            fi, fp = row["FwIndex"].upper(), row["FwPrimer"].upper()
            ri, rp = row["RvIndex"].upper(), row["RvPrimer"].upper()
            if not (fp.startswith(fi) and rp.startswith(ri)) or len(fp) <= len(fi):
                sys.exit("ERROR: FwPrimer/RvPrimer must be index + tail "
                         "(use LongPlex_set*_96_barcode.txt, not the _minibar file)")
            t5, t7 = fp[len(fi):], rp[len(ri):]
            tail5 = tail5 or t5
            tail7 = tail7 or t7
            if t5 != tail5 or t7 != tail7:
                sys.exit("ERROR: tails are not constant across rows")
            i5[name] = fi
            i7[name] = ri
    return i5, i7, tail5, tail7

# ---------- per-end calling ----------
def call_end(win, ref, args):
    """Return (etype, well, tail_ed, idx_ed) for one end window.
    etype: 'i5' | 'i7' | 'amb' (both tails similar) | None (no tail)."""
    i5, i7, tail5, tail7 = ref
    d5, s5, _ = infix(tail5, win, args.tail_ed)
    d7, s7, _ = infix(tail7, win, args.tail_ed)
    if d5 is None and d7 is None:
        return None, None, None, None
    big = 10 ** 6
    a, b = (d5 if d5 is not None else big), (d7 if d7 is not None else big)
    if abs(a - b) < args.tail_margin:
        return "amb", None, min(a, b), None
    etype, tstart, td, pool = (("i5", s5, a, i5) if a < b else ("i7", s7, b, i7))
    lo = max(0, tstart - 10 - args.idx_slack)
    region = win[lo:tstart + args.idx_slack]
    if len(region) < 8:
        return etype, None, td, None
    scores = []
    for well, idx in pool.items():
        d, _, _ = infix(idx, region, args.idx_ed + args.idx_margin)
        if d is not None:
            scores.append((d, well))
    if not scores:
        return etype, None, td, None
    scores.sort()
    best_d, best_w = scores[0]
    second = scores[1][0] if len(scores) > 1 else big
    if best_d <= args.idx_ed and second - best_d >= args.idx_margin:
        return etype, best_w, td, best_d
    return etype, None, td, None

# ---------- fastq ----------
def read_fastq(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().strip()
            fh.readline(); fh.readline()
            yield h[1:].split()[0], s.upper()

# ---------- main ----------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("barcode_ref")
    ap.add_argument("fastq", nargs="+")
    ap.add_argument("-n", "--max-reads", type=int, default=200000)
    ap.add_argument("-w", "--window", type=int, default=150)
    ap.add_argument("--min-len", type=int, default=1000)
    ap.add_argument("--tail-ed", type=int, default=8, help="max edits for tail (default 8)")
    ap.add_argument("--tail-margin", type=int, default=3,
                    help="i5 vs i7 tail must differ by >= this (default 3)")
    ap.add_argument("--idx-ed", type=int, default=1, help="max edits for index (default 1)")
    ap.add_argument("--idx-margin", type=int, default=1,
                    help="best index must beat 2nd best by >= this (default 1)")
    ap.add_argument("--idx-slack", type=int, default=3)
    ap.add_argument("--per-read", help="optional TSV of per-read calls")
    ap.add_argument("-o", "--out", help="summary file (default: stdout)")
    args = ap.parse_args()

    ref = load_reference(args.barcode_ref)
    pr = open(args.per_read, "w") if args.per_read else None
    if pr:
        pr.write("read_id\tlen\tstart_type\tstart_well\tend_type\tend_well\tclass\n")

    n = skipped = 0
    end_types = Counter()
    tail_pairs = Counter()                 # by tail type only
    classes = Counter()                    # by type + well agreement
    per_well = defaultdict(Counter)
    t0 = time.time()

    for fq in args.fastq:
        for rid, seq in read_fastq(fq):
            if n >= args.max_reads:
                break
            if len(seq) < max(args.min_len, 2 * args.window):
                skipped += 1
                continue
            n += 1
            a = call_end(seq[:args.window], ref, args)
            b = call_end(rc(seq[-args.window:]), ref, args)
            ta, wa, tb, wb = a[0], a[1], b[0], b[1]
            for t in (ta, tb):
                end_types[t or "none"] += 1

            typed = [t for t in (ta, tb) if t in ("i5", "i7")]
            if len(typed) == 2:
                ptype = "/".join(sorted(typed))        # i5/i5, i5/i7, i7/i7
                tail_pairs[ptype] += 1
                if wa and wb:
                    cls = f"{ptype} same-well" if wa == wb else f"{ptype} DIFFERENT wells"
                    if wa == wb:
                        per_well[wa][ptype] += 1
                else:
                    cls = f"{ptype} index uncalled at >=1 end"
            elif len(typed) == 1:
                tail_pairs["one end only"] += 1
                w = wa if ta in ("i5", "i7") else wb
                cls = "one end only, well called" if w else "one end only, index uncalled"
                if w:
                    per_well[w]["one-end"] += 1
            else:
                amb = "amb" in (ta, tb)
                tail_pairs["ambiguous tail" if amb else "no tail"] += 1
                cls = "ambiguous tail" if amb else "no tail at either end"
            classes[cls] += 1
            if pr:
                pr.write(f"{rid}\t{len(seq)}\t{ta}\t{wa}\t{tb}\t{wb}\t{cls}\n")
        if n >= args.max_reads:
            break

    if pr:
        pr.close()

    # ---------- report ----------
    out = open(args.out, "w") if args.out else sys.stdout
    def P(s=""): print(s, file=out)
    pct = lambda x, d: f"{100 * x / d:6.2f}%" if d else "   n/a"

    P("=" * 72)
    P(" LongPlex adapter pair-type test")
    P(f" reference : {args.barcode_ref}")
    P(f" fastq     : {', '.join(args.fastq)}")
    P(f" aligner   : {'edlib' if HAVE_EDLIB else 'pure-python fallback'}")
    P(f" params    : window={args.window} tail_ed<={args.tail_ed} tail_margin>={args.tail_margin} "
      f"idx_ed<={args.idx_ed} idx_margin>={args.idx_margin}")
    P(f" reads examined: {n:,}   (skipped < {max(args.min_len, 2*args.window)} bp: {skipped:,})"
      f"   time {time.time()-t0:.0f}s")
    P("=" * 72)

    n5, n7 = end_types["i5"], end_types["i7"]
    P("\n--- 1. End types (2 ends per read) ---")
    for k in ("i5", "i7", "amb", "none"):
        P(f"  {k:<6} {end_types[k]:>10,}  {pct(end_types[k], 2*n)}")
    p = n5 / (n5 + n7) if (n5 + n7) else 0
    q = 1 - p
    P(f"  p(i5 | typed end) = {p:.3f}")

    two = sum(tail_pairs[k] for k in ("i5/i7", "i5/i5", "i7/i7"))
    P("\n--- 2. Pair types among reads with BOTH ends typed (the test) ---")
    P(f"  reads with both ends typed: {two:,}  ({pct(two, n).strip()} of reads)")
    P(f"  {'pair':<8}{'observed':>12}{'obs %':>10}{'expected %':>13}   (expected = independent ends)")
    for k, e in (("i5/i7", 2 * p * q), ("i5/i5", p * p), ("i7/i7", q * q)):
        P(f"  {k:<8}{tail_pairs[k]:>12,}{pct(tail_pairs[k], two):>10}{100*e:>12.2f}%")

    P("\n--- 3. All reads by class ---")
    for k, v in sorted(classes.items(), key=lambda kv: -kv[1]):
        P(f"  {k:<40}{v:>10,}  {pct(v, n)}")

    same = sum(v for k, v in classes.items() if k.endswith("same-well"))
    diff = sum(v for k, v in classes.items() if "DIFFERENT" in k)
    strict = classes.get("i5/i7 same-well", 0)
    P("\n--- 4. What this means for demux ---")
    P(f"  strict i5/i7 pair (what minibar requires): {strict:>10,}  {pct(strict, n)}")
    P(f"  both ends same well, any type            : {same:>10,}  {pct(same, n)}")
    P(f"  both ends called, DIFFERENT wells        : {diff:>10,}  {pct(diff, n)}"
      f"   (hybrid rate among two-called: {pct(diff, same + diff).strip()})")

    P("\n--- 5. Wells with same-well or one-end reads (top 20) ---")
    P(f"  {'well':<8}{'i5/i7':>10}{'i5/i5':>10}{'i7/i7':>10}{'one-end':>10}{'total':>10}")
    tops = sorted(per_well.items(), key=lambda kv: -sum(kv[1].values()))[:20]
    for w, c in tops:
        P(f"  {w:<8}{c['i5/i7']:>10,}{c['i5/i5']:>10,}{c['i7/i7']:>10,}"
          f"{c['one-end']:>10,}{sum(c.values()):>10,}")
    P("=" * 72)
    if args.out:
        out.close()

if __name__ == "__main__":
    main()
