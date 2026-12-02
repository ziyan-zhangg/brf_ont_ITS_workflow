#!/bin/bash
# preflight_longplex_samepair.sh — check run_longplex_samepair.qsub before qsub.
# Runs on a login node in under a minute. Reads the settings from the qsub
# itself, so it checks exactly what the job will use. Writes only to $PF.
#
#   bash preflight_longplex_samepair.sh /path/to/run_longplex_samepair.qsub
set -uo pipefail
Q=${1:?usage: bash preflight_longplex_samepair.sh run_longplex_samepair.qsub}
module load python3/3.12.1
PF=/g/data/vz35/ziyan/longplex_preflight_$(date +%Y%m%d_%H%M%S)
mkdir -p "$PF"
fail=0
ok()   { echo "  OK    $*"; }
bad()  { echo "  FAIL  $*"; fail=1; }
warn() { echo "  WARN  $*"; }

# pull the plain VAR=value settings out of the qsub (no command substitution)
eval "$(grep -E '^(run_name|samplesheet_orig|barcode_base|output_dir|filter_stage|run_qc_report|min_quality|min_length|max_length|primer_mismatch|barcode_mismatch|minibar_method|trim_mode|run_chopper|run_cutadapt|tools_dir|samepair_dir)=' "$Q" | sed 's/\${date_stamp}/PREFLIGHT/; s/#.*$//')"
tools_dir=${tools_dir%/}
MINIBAR=/g/data/vz35/ONT_16s_workflow/tools/minibar/minibar.py

echo "== 1. Settings"
echo "  run_name=$run_name"
echo "  samplesheet_orig=$samplesheet_orig"
echo "  filter_stage=$filter_stage  min_length=$min_length  max_length=$max_length"
echo "  minibar: -e $barcode_mismatch -E $primer_mismatch -M $minibar_method   trim_mode=$trim_mode"
echo "  run_chopper=$run_chopper  run_cutadapt=$run_cutadapt"
[[ $run_chopper == 0 ]] && echo "  (Chopper off: min_length/max_length only set the demux QC window)"
[[ $run_cutadapt == 1 && $trim_mode == minibar ]]     && bad "run_cutadapt=1 needs trim_mode=cutadapt (the qsub will refuse it)"
[[ $minibar_method == 1 ]] && ok "minibar_method=1" || bad "minibar_method must be 1 for this layout"
[[ $primer_mismatch == 9 ]] || warn "primer_mismatch=$primer_mismatch (tested value is 9)"
grep -q '^#PBS -l storage=gdata/vz35' "$Q" && ok "storage=gdata/vz35" || bad "missing -l storage=gdata/vz35"

echo "== 2. Files and tools"
mapfile -t fq < <(find "/g/data/vz35/PromethION_data/sequencer_uploads/${run_name}" -type d -name fastq_pass 2>/dev/null)
if [[ ${#fq[@]} -eq 1 ]]; then
    n=$(ls "${fq[0]}"/*.fastq.gz 2>/dev/null | wc -l)
    ok "one fastq_pass: ${fq[0]}  ($n fastq.gz files)"
else
    bad "expected 1 fastq_pass under run_name, found ${#fq[@]}"
fi
[[ -f $samplesheet_orig ]] && ok "sample sheet exists" || bad "sample sheet not found (still EDIT_ME?)"
[[ -f $barcode_base ]] && ok "barcode_base exists" || bad "barcode_base not found"
for f in "$tools_dir/generate_primer_setup.py" "$tools_dir/filter_chopper_demux_minibar.py" \
         "$tools_dir/cutadapt_2pass.py" "$samepair_dir/make_longplex_samepair_inputs.py" \
         "$samepair_dir/summarise_samepair.py" "$MINIBAR"; do
    [[ -f $f ]] && ok "$(basename "$f")" || bad "missing $f"
done
python3 "$tools_dir/filter_chopper_demux_minibar.py" -h 2>/dev/null | grep -q -- --minibar-method \
    && ok "core script has --minibar-method" || bad "core script lacks --minibar-method (patch not applied?)"
if [[ $run_chopper == 0 || $run_cutadapt == 0 ]]; then
    python3 "$tools_dir/filter_chopper_demux_minibar.py" -h 2>/dev/null | grep -q -- --no-chopper         && ok "core script has --no-chopper/--no-cutadapt"         || bad "core script lacks --no-chopper/--no-cutadapt (update tools_dir)"
fi
[[ -e $output_dir ]] && warn "output dir pattern exists: $output_dir"
[[ $fail == 0 ]] || { echo; echo "Fix the FAIL lines first."; exit 1; }

echo "== 3. Sample sheet"
python3 - "$samplesheet_orig" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1])))
print(f"  {len(rows)} samples")
for r in rows: print(f"    {r.get('Client',''):<10} {r.get('Sample_ID',''):<15} {r.get('Barcode','')}")
PY

echo "== 4. Pre-steps (expand + primer setup), into $PF"
python3 "$samepair_dir/make_longplex_samepair_inputs.py" "$samplesheet_orig" "$barcode_base" -o "$PF" --prefix LongPlex_samepair \
    | sed 's/^/  /' || { bad "expansion failed"; exit 1; }
python3 "$tools_dir/generate_primer_setup.py" "$PF/LongPlex_samepair_samplesheet.csv" \
    -b "$PF/LongPlex_samepair_barcode_minibar.txt" -o "$PF" --date PF >/dev/null \
    && mv "$PF/ITS_primer_setup_PF.txt" "$PF/ITS_primer_setup_minibar_PF.txt" || { bad "generator (minibar) failed"; exit 1; }
python3 "$tools_dir/generate_primer_setup.py" "$PF/LongPlex_samepair_samplesheet.csv" \
    -b "$PF/LongPlex_samepair_barcode.txt" -o "$PF" --date PF >/dev/null || { bad "generator (cutadapt) failed"; exit 1; }
rows=$(($(wc -l < "$PF/ITS_primer_setup_minibar_PF.txt") - 1))
ok "primer setup files: $rows rows each (3 per sample)"
head -4 "$PF/ITS_primer_setup_minibar_PF.txt" | sed 's/^/    /'

echo "== 5. Minibar -M $minibar_method on 5,000 reads of the first chunk"
first=$(ls "${fq[0]}"/*.fastq.gz | head -1)
zcat "$first" | head -20000 > "$PF/test.fastq"
( cd "$PF" && python3 "$MINIBAR" -e "$barcode_mismatch" -E "$primer_mismatch" -l 200 -M "$minibar_method" -F \
      ITS_primer_setup_minibar_PF.txt test.fastq > minibar.log 2>&1 )
if grep -q "Not valid for Method" "$PF/minibar.log"; then bad "minibar refused the file:"; cat "$PF/minibar.log"; exit 1; fi
tr '\r' '\n' < "$PF/minibar.log" | grep "seqs:" | tail -1 | sed 's/^/  /'
python3 - "$PF" <<'PY'
import glob, os, sys
from collections import defaultdict
d = sys.argv[1]; c = {}
for f in glob.glob(os.path.join(d, "sample_*.fastq")):
    c[os.path.basename(f)[7:-6]] = sum(1 for _ in open(f)) // 4
tot = sum(c.values()) or 1
by = defaultdict(lambda: [0, 0, 0])
for s, n in c.items():
    if s in ("unk", "Multiple_Matches"): continue
    k = 1 if s.endswith("_i5") else 2 if s.endswith("_i7") else 0
    by[s[:-3] if k else s][k] += n
print(f"  {'sample':<16}{'i5/i7':>8}{'_i5':>8}{'_i7':>8}")
for s in sorted(by): print(f"  {s:<16}{by[s][0]:>8}{by[s][1]:>8}{by[s][2]:>8}")
a = sum(sum(v) for v in by.values())
print(f"  assigned {a}/{tot} ({100*a/tot:.1f}%)   unk {c.get('unk',0)}   Multiple_Matches {c.get('Multiple_Matches',0)}")
PY
echo
echo "Preflight done. Nothing was submitted. Scratch files: $PF (safe to delete)."
