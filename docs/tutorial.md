# Tutorial: from genomes or reads to a call

This is the one tutorial. Blocks marked ` ```sh run ` are executed in order by
[`scripts/tutorial/run_howto.py`](../scripts/tutorial/run_howto.py), which then checks the results against pinned values.
CI runs it on Linux and macOS ([`.github/workflows/howto.yml`](../.github/workflows/howto.yml)), so those commands are the
ones that work. Plain ` ``` ` blocks are for you to read, copy and adapt.

You need a GmG checkout (or a release binary, or the container `ghcr.io/stajichlab/gmg`), Rust through
[pixi](https://pixi.sh) or your own toolchain, `curl`, gzip, and about 250 MB of disk. The steps take a few minutes on a
fast connection.

## 0. Build the tools (once)

```sh
cd ~/projects/GmG                 # your checkout
pixi run build                    # builds gmg and popsketch into target/release/
export GMG_ROOT=$PWD
export PATH="$GMG_ROOT/target/release:$PATH"
```

Work in a new folder, not in the checkout:

```sh
mkdir -p ~/gmg_tutorial && cd ~/gmg_tutorial
```

## 1. Get the reference index

The reference is one file. Two indexes are published in the release
[`index-2026.10.5`](https://github.com/stajichlab/GmG/releases/tag/index-2026.10.5):

* `bfd-reps-2026.10.5-s20000.gmgi` (67 MB): the best genome of each species, sketched at scaled 20000. This tutorial uses
  it. It is fast, but it calls fewer species: the nearest representatives of two species can disagree on the name.
* `bfd-2026.10.5-s10000.gmgi` (213 MB): all 23,677 genomes at scaled 10000, the production index and the one the shipped
  thresholds were calibrated on. Use it when the species matters.

```sh run
IDX=bfd-reps-2026.10.5-s20000.gmgi
REL=https://github.com/stajichlab/GmG/releases/download/index-2026.10.5
sha256check() { if command -v sha256sum >/dev/null 2>&1; then sha256sum -c -; else shasum -a 256 -c -; fi; }
[ -s "$IDX" ] || curl -fSL --retry 3 -o "$IDX" "$REL/$IDX"
curl -fsSL -o SHA256SUMS "$REL/SHA256SUMS"
grep "  $IDX\$" SHA256SUMS | sha256check
gmg info "$IDX" | grep -E '^(genomes|manifest.note)'
```

`OK` means the download is intact; `FAILED` means delete the file and run the block again. `gmg info` prints what the index
holds (7,479 genomes for the representatives index). From here on `gmg run`, `gmg guess` and `popsketch run --index` need no
network. To use the full index, set `IDX` to `bfd-2026.10.5-s10000.gmgi` and download it the same way.

## 2. Genomes

### 2a. Example genomes

`scripts/fetch_examples.sh` downloads six small public assemblies from NCBI: five fungi and one bacterium (a negative
control), about 17 MB in total. To use your own genomes, put them in a folder: `gmg run` searches it recursively and reads
`.fa .fna .fasta .fas .ffn .fsa .seq .dna`, optionally gzipped, zstd, bzip2 or xz.
**Species complexes (optional, *Fusarium*).** The *F. oxysporum* species complex (FOSC) and other complexes come from a table kept in PopSeq (`catalog/labels/species_complexes.csv` in https://github.com/stajichlab/PopSeq; FusariumID is its authority, and the *F. graminearum* species complex comes from a published list). Download it with `scripts/fetch_species_complexes.sh complexes.csv` (add `--ref <commit>` to pin a version) and add `--species-complexes complexes.csv` to `gmg run` or `gmg guess`. With the flag, a FOSC genome gets the complex in place of a species name (`withheld` code `species_complex`), and an input that holds a second complex of the same genus is flagged `complex_mixture_suspected`; without it, no complex is reported and the species name stands.

## 2. Reads (DNA or RNA)

```sh run
"$GMG_ROOT/scripts/fetch_examples.sh" genomes
ls genomes
```

### 2b. Classify them

```sh run
gmg run genomes/ --index "$IDX" -o scored/
printf '%-17s %-9s %-7s %-20s %-26s %s\n' query status rank genus species ANI
awk -F'\t' 'NR>1 {printf "%-17s %-9s %-7s %-20s %-26s %s\n", $1, $4, $5, ($10==""?"-":$10), ($11==""?"-":$11), $29}' scored/results.tsv
```

`scored/` holds `results.tsv` (one row per genome), `hits.tsv` (the closest reference genomes), `run.json` (how the run was
made), `results.jsonl` (the raw records) and `report.html`. Open the report in a browser for the evidence behind each call.
Read `status` first:

| status | meaning |
|---|---|
| `ok` | a genus or species was called; `best_rank` is the deepest rank reached |
| `low_confidence` | only a higher rank is called; `tentative_genus` names the nearest genus when the evidence stops short |
| `no_match` | nothing in the reference is close enough: not a fungus, a lineage the reference lacks, or too little of the genome. The bacterium ends up here, as it should |
| `error` | the file could not be read; `error_code` and `message` say why |

The yeasts and *Malassezia* stop at genus with the representatives index, because its nearest representatives disagree on the
species name. The full index calls them.

Every rank that is not called has a `withheld` value that says why, for example `ani_below_cutoff` (ANI below the threshold
of that rank) or `too_few_shared_hashes`. One code needs a note: `reference_too_large` means the best hit is a reference
genome bigger than the reference-size cap (1e8 bp by default: 10,000 hashes at scaled 10000, or 5,000 at scaled 20000) and
its ANI is below 0.90. Such a hit is almost always a chance match to a large genome, so every rank is withheld, including a
tentative genus. The cap is on by default from v0.4.0; the rule and its evidence are in [recalibration.md](recalibration.md).

### 2c. One genome

```sh run
gmg guess --index "$IDX" genomes/GCA_056321735.1.fna.gz --format table
```

`--format table` prints one line, for example `genome.fa.gz  Agaricus  (genus, ANI 0.9846; species withheld: ANI 0.9846 <
0.9938)`. `--format tsv` and `--format json` give the same information for scripts.

**Species complexes (optional, *Fusarium*).** The *F. oxysporum* species complex (FOSC) and other complexes come from a table kept in PopSeq (`catalog/labels/species_complexes.csv` in https://github.com/stajichlab/PopSeq; FusariumID is its authority, and the *F. graminearum* species complex comes from a published list). Download it with `scripts/fetch_species_complexes.sh complexes.csv` (add `--ref <commit>` to pin a version) and add `--species-complexes complexes.csv` to `gmg run` or `gmg guess`. With the flag, a FOSC genome gets the complex in place of a species name (`withheld` code `species_complex`), and an input that holds a second complex of the same genus is flagged `complex_mixture_suspected`; without it, no complex is reported and the species name stands.

### 2d. Score against known answers

If you know what the genomes are, `gmg validate` scores the calls: precision (of the calls made, how many were right) and
recall (of the inputs with a known answer, how many got a call). The truth table has an `id` column that matches
`query_id` and one column per rank; a blank cell is not scored.

```sh run
cat > truth.tsv <<'EOF'
id	genus	species
GCA_059919235.1	Saccharomyces	Saccharomyces cerevisiae
GCA_056321735.1	Schizosaccharomyces	Schizosaccharomyces pombe
GCA_051943995.1	Malassezia	Malassezia restricta
GCA_982436685.1	Wallemia	Wallemia ichthyophaga
GCA_985809295.1	Vavraia	Vavraia culicis
EOF
gmg validate scored/results.tsv truth.tsv -o validation/ --title "Examples"
grep -A3 '^| rank' validation/validation.md
```

The genus row shows precision and recall of 1.000. The species row shows recall 0.600: the two genomes that stopped at genus
above (*S. cerevisiae* and *Malassezia*) are the two missing at species. `validation/validation.html` adds calibration tables
and the most frequent wrong calls; `validation.tsv` has every number in long format.

## 3. Reads (DNA or RNA)

Point `gmg run` at a folder of FASTQ files (`.fq`, `.fastq`, optionally gzipped):

```
gmg run reads/ --index bfd-2026.10.5-s10000.gmgi -o results/ --max-reads 1000000
```

* **Pairs and lanes.** R1/R2 and lane-split files of one sample (`S1_L001_R1_001.fastq.gz`, `S1_L001_R2_001.fastq.gz`, ...)
  are merged into one row. When the names do not show the pairing, use a sample sheet (`id`, `path`, and optionally
  `expected`):

  ```
  id	path	expected
  strainA	data/forward.fastq.gz	Fusarium gamma
  strainA	data/reverse.fastq.gz
  strainB	data/assembly.fa
  ```

  ```
  gmg run --sample-sheet samples.tsv --index bfd-2026.10.5-s10000.gmgi -o results/
  ```

  With `expected`, `results.tsv` gets `expected_match` (yes or no), so disagreements show at a glance.
* **Species on reads.** A read set gets a species call only at ANI 0.99 (the reads cutoff, `READS_SPECIES_MIN_ANI`; an
  assembly uses 0.9938), because sequencing errors lower the ANI of a read set. A genus call needs about 0.5x coverage
  (100,000 reads of a 30 Mb genome).
* **Abundance.** Reads default to `--min-abund 2`. Use `--min-abund auto` at 10x or more: it takes the cutoff from the valley
  of the k-mer abundance histogram.
* **Long reads (ONT, PacBio).** HiFi and ONT R10.4 (error at most 3%) need nothing special. For ONT R9.4 and PacBio CLR
  (5-15% error), expect a genus, rarely a species, from about 5x, and look for the `high_error_reads` flag in `qc_flags`.
  Never use `--min-abund 1` for long reads. Numbers: [`reports/validation/long_reads.md`](../reports/validation/long_reads.md).

## 4. popsketch: a set of samples

`popsketch` takes a set of samples (reads or assemblies), checks each against the rest of the set, and for the samples that
pass shows coarse structure: a PCA, clusters and a tree. Its checks are relative to the set, so they need enough samples.
Below 8 samples the size, shoulder and unrelated-to-cohort checks do not run.

### 4a. A set with known problems (offline, a few seconds)

`popsketch demo` writes 32 simulated read sets with five planted problems and a mislabelled sample, so you can see the audit
catch them. It needs no network.

```sh run
popsketch demo -o demo/
popsketch run demo/reads -o demo_out/ --labels demo/labels.tsv --scaled 5 --max-bases 0
awk -F'\t' '$3=="excluded" {print $1, $4}' demo_out/qc.tsv
```

The five excluded samples are `foreign` (another organism), `half` (half the genome missing), `lowcov0` and `lowcov1` (too
little coverage) and `mixed` (a second genome). `demo_out/label_check.tsv` flags `g0s0` as labelled `group1` but closest to
`group0`. `--scaled 5 --max-bases 0` suits these 120 kb genomes; for real fungal genomes leave both at their defaults.

### 4b. A few real genomes

Three of the fungi above plus the reference strain *Saccharomyces cerevisiae* S288C (NCBI accession GCF_000146045.2, 3.8 MB).
Files are copied, not linked: popsketch skips symbolic links.

```sh run
mkdir -p cohort
cp genomes/GCA_059919235.1.fna.gz genomes/GCA_056321735.1.fna.gz cohort/
URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.fna.gz
curl -fsSL --retry 3 -o cohort/GCF_000146045.2.fna.gz "$URL"
echo "1ec41f951b35f2752d5065edeafe6972455609d4383fb36dae12519a60b27a73  cohort/GCF_000146045.2.fna.gz" | sha256check
popsketch run cohort/ -o popsketch_cohort/ --index "$IDX"
awk -F'\t' '{print $1, $3, $4}' popsketch_cohort/qc.tsv
awk -F'\t' '{print $1, $2}' popsketch_cohort/clusters.tsv
```

The two *S. cerevisiae* strains are the same species; *S. pombe* is not. The index calls the *S. pombe* genome
*Schizosaccharomyces*, and popsketch flags it `different_organism` because most of the set is *Saccharomyces*. Three samples
are too few for a cluster, so `clusters.tsv` says `NA`. Two limits to expect in a bigger run:

* The index-based check flags a genome only when its genus differs from most of the set. It does not flag a non-fungal
  genome: the *E. coli* example, if added to this cohort, stays in the analysis with no flag.
* Below 8 samples the cohort-relative checks are skipped, and the report does not say so yet.

For reads, point `popsketch run` at a folder of reads (R1/R2 and lanes are merged by name), add a label file with `--labels`,
and see [popsketch.md](popsketch.md). Sketching reads takes about 45 s per sample per core for 1 Gb, so run real read sets on
a cluster.

## 5. How far to trust a call

The shipped thresholds (`known`, the default) were calibrated on the full BFD index to about 95% precision per rank
(`reports/validation/README.md`):

| rank | a call needs |
|---|---|
| family | ANI at least 0.7715, vote consistency 0.9 |
| genus | ANI at least 0.90, consistency 0.9; a genus between 0.7765 and 0.90 is a `tentative_genus`, not a call |
| species | ANI at least 0.9938 for assemblies, 0.99 for reads |

On top of these, the reference-size cap (section 2b) withholds every rank when the best hit is a reference above 1e8 bp at
ANI below 0.90.

* `--thresholds novel` is the stricter set for queries that may belong to a genus absent from the reference;
  `--thresholds permissive` is the older, lower genus cutoff; `--thresholds FILE.json` loads your own set. A file sets only
  the keys it names. To switch the reference-size cap off in a file, set `"max_ref_bp": null`.
* QC flags (`short_genome`, `fragmented`, `few_hashes`, ...) explain a result; they never change a call (`docs/qc.md`).
* A contaminated or mixed sample is classified as one organism. The flag `mixture_suspected` (with `second_taxon` and
  `explained_fraction`) marks an input in which a second fungal *genus* in the reference explains at least 1% of the hashes.
  It cannot see a second organism that is not in the reference, bacteria, human DNA, or a second species of the same genus.
* GmG assumes the input is a fungus. Bacterial and viral genomes come out `no_match`, but plant, animal and protist genomes
  can get a (wrong) fungal phylum, class, order or family at low confidence; they never reach a genus or species call
  (`reports/validation/negative_controls.md`).

## 6. Other outputs

```
gmg report results/ --format all     # report.html, report.md + figures/*.svg, report.pdf
```

`--report-format all` on `gmg run` does the same in one step. All formats come from the same run.

```
gmg completions bash > ~/.local/share/bash-completion/completions/gmg
gmg completions zsh  > ~/.zfunc/_gmg
gmg man | gzip > ~/.local/share/man/man1/gmg.1.gz
```

Exit codes: 0 finished (unreadable inputs are rows with `status=error`), 1 could not run, 2 usage error. `--resume` reuses
finished inputs after an interruption.

## 7. Check your own results against truth

Section 2d runs `gmg validate` on six genomes. For a larger test set, the same command reports precision and the share called
per rank (with 95% intervals), calibration by ANI, the most frequent wrong calls, and the same tables by group:

```
gmg validate results/results.tsv truth.tsv -o validation/ --title "My test set"
```

`truth.tsv` has an `id` column (the `query_id` of `results.tsv`), any of `phylum class order family genus species` (a blank
cell is not scored) and optional grouping columns. Precision is correct among the calls made; recall counts an input with no
call as missed.

## What the tutorial checks

`run_howto.py` runs the blocks above and then asserts:

* the index is the pinned file (its SHA-256 is the one in `data/golden/INDEX.txt`);
* the six examples get the same status, rank, calls, flags and top hit as the golden panel pins for this index
  (`data/golden/expected.tsv`), and the ANI is within 0.0005;
* `gmg validate` gives genus precision 1.000 and species recall 0.600;
* `popsketch demo` excludes exactly the five planted samples and flags `g0s0` in the label check;
* the cohort flags *S. pombe* `different_organism` and leaves the two *S. cerevisiae* strains unflagged, and both reports exist.

Run it yourself from the checkout (about 2 minutes plus the downloads):

```sh
pixi run howto
```

It exits 1 and names the block that failed if a command fails or a check does not hold.
