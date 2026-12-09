# LongPlex on the ITS workflow: cheat sheet

Demultiplex an ONT run of a seqWell LongPlex pool (tagmentation + PCR, LSK114
ligation) with the ITS workflow scripts. Each sample is split by adapter pair
type, then trimmed by minibar. History and numbers: `changelog_longplex.txt`.

> **LongPlex (unique-dual) only.** `-M 1` and the same-end rows are wrong for
> the combinatorial IDT ITS set. ITS runs use `../run_script.qsub` unchanged.

## What you get

Each sample becomes three demux rows, all on the sample's own well:

| Output file | Read structure | Typical share |
|---|---|---|
| `<S>.fastq.gz` | i5 … RC(i7) | ~49% |
| `<S>_i5.fastq.gz` | i5 … RC(i5) | ~29% |
| `<S>_i7.fastq.gz` | i7 … RC(i7) | ~21% |

All three are valid reads of sample `<S>`. Reads whose two ends name different
wells (hybrids) stay in `sample_unk`. Adapters are trimmed (minibar `-T`);
orientation is left as sequenced.

## Files

| File | Role |
|---|---|
| `run_longplex_samepair.qsub` | The job. Edit the variables block only. |
| `preflight_longplex_samepair.sh` | Checks the qsub before you submit. |
| `make_longplex_samepair_inputs.py` | Pre-step 0: 1 row/sample → 3 rows/sample. |
| `summarise_samepair.py` | Post-step: one line per sample, 3 pair types. |
| `longplex_end_pairs.py` | Diagnostic: counts i5/i7, i5/i5, i7/i7 per read. |
| `changelog_longplex.txt` | What changed and why. |

Also needed: `LongPlex_set1_96_barcode.txt` (index + tail; **not** the
`_minibar` file), and v1.03+ of `filter_chopper_demux_minibar.py`
(`--minibar-method`, `--trim-mode`).

## Run it

**1. Sample sheet**: same format as ITS, one row per sample, Barcode = `LP1_<well>`:

```
Client,Sample_ID,Barcode
Yuxuan,YX-3A,LP1_E02
Yuxuan,YX-5A,LP1_F02
```

Don't add `_i5`/`_i7` rows yourself; Pre-step 0 does that.

**2. Edit the variables block** of `run_longplex_samepair.qsub`:

| Variable | Set to |
|---|---|
| `run_name` | run folder under `sequencer_uploads/` (must contain one `fastq_pass`) |
| `samplesheet_orig` | the sheet from step 1 |
| `barcode_base` | `LongPlex_set1_96_barcode.txt` (index + tail) |
| `run_chopper` | `0` (default): no length/Q filter. `1`: filter to `min_length` / `max_length` |
| `min_length` / `max_length` | what the client wants (default 4000 / 1000000); applied only with `run_chopper=1`, otherwise they set the demux QC window |
| `samepair_dir` | folder holding the two helper scripts (e.g. this `longplex/`) |

Leave as is: `minibar_method=1`, `trim_mode=minibar`, `run_cutadapt=0`,
`barcode_mismatch=1`, `primer_mismatch=9`, `run_qc_report=0`.
(`run_cutadapt=1` is refused unless `trim_mode=cutadapt`; with
`trim_mode=minibar` the read ends are trimmed by minibar `-T` either way.)

**3. Preflight** (login node, < 1 min, submits nothing):

```bash
module load python3/3.12.1
bash preflight_longplex_samepair.sh /path/to/run_longplex_samepair.qsub
```

All `OK`, and in step 5 every sample has reads in all three columns.
Low % assigned there is normal: it is 5,000 unfiltered reads.

**4. Submit**: `qsub run_longplex_samepair.qsub`

## Outputs

In `minibar_output/ONT_LongPlex_samepair_<date>/`:

- `integrated_demultiplexing/<Client>/<S>{,_i5,_i7}.fastq.gz`: delivered reads
- `run_log_<date>/samepair_summary.txt`: **read this first**
- `run_log_<date>/read_counts_summary.txt`: full table
- `integrated_demultiplexing/sample_unk.fastq`: unassigned, **unfiltered**

Reading the summary (post mode):

- `% of Input` uses **raw** reads as the denominator, short reads included, so
  it looks low. Compare runs by absolute read counts, or rerun with
  `run_chopper=1 filter_stage=pre` for a filtered denominator.
- With the default `run_chopper=0`, delivered = `raw_demuxed` and the
  `post_chopper` / `pct_retained` columns are blank. With `run_chopper=1`,
  `raw_demuxed` − delivered = reads removed by Chopper (length/quality).
- `post_cutadapt` columns are blank: cutadapt is skipped in `trim_mode=minibar`.
- i5/i7 share should be ~47–50% in every sample. One sample far off = check it.

**One file per sample for delivery** (gzip files concatenate safely):

```bash
cd integrated_demultiplexing/<Client>
for s in YX-3A YX-5A; do cat $s.fastq.gz ${s}_i5.fastq.gz ${s}_i7.fastq.gz > ${s}_all.fastq.gz; done
```

## Known limits

- **One-end-only reads (~15% of ≥ 4 kb reads) are not assigned.** Minibar needs
  a barcode at both ends. Recovering them needs a separate single-end step.
- **Adapters inside reads** (concatemers, PCR chimeras) are not removed; only
  read ends are trimmed.
- Expect ~2% hybrids (to `sample_unk`). More PCR cycles → more hybrids.

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `SyntaxError: future feature annotations` | Run `module load python3/3.12.1` first. |
| `Not valid for Method 2 ...` / run stops | `minibar_method` must be 1 for this layout. |
| `has no --minibar-method option` | Core script older than v1.03. |
| `FwPrimer/RvPrimer must be index + tail` | `barcode_base` points at the `_minibar` file. |
| `_i5`/`_i7` files nearly empty | Barcodes were entered reverse-complemented. Use sequences as in the reference. |
| `expected 1 fastq_pass, found N` | Make `run_name` point one level deeper. |

## Diagnostic: count pair types directly

```bash
python3 longplex_end_pairs.py LongPlex_set1_96_barcode.txt <one fastq_pass file> \
    -n 200000 -o end_pair_summary.txt     # needs edlib in the active venv
```

Expected for independent ends: i5/i7 ≈ 2pq, i5/i5 ≈ p², i7/i7 ≈ q²
(p = share of i5 ends, ~0.54 on the first pool).
