# sourced by the GmG HPCC job scripts. Every value can be set in the environment before sourcing (or before `sbatch`,
# which passes the environment to the job), so a run can go somewhere else without editing the scripts.
#
#   GMG_SHARED_RUNS  the lab's existing run folder: binaries, indexes, releases, reads and the results made so far.
#   GR               the run root the job scripts read from and write to. Default: $GMG_SHARED_RUNS, because the job
#                    scripts read their inputs (bin/gmg, index/, release/, reads/, truthset/) from $GR and those already
#                    live there. For one-off or exploratory runs set GR to a folder of your own, for example
#                    GR=$HOME/projects/GmG/runs/<what>, and copy or link the inputs the job needs into it.
#   GMG_PARTITION    Slurm partition for new jobs. Default: stajichlab (the lab's partition for new jobs). The job
#                    scripts still carry their old `#SBATCH -p` line; submit with scripts/hpcc/submit.sh, which passes
#                    `-p "$GMG_PARTITION"` on the sbatch command line (that overrides the #SBATCH line).
#   POPSEQ_LABELS    PopSeq catalog/labels/assembly_labels.csv.gz for the curated species of reference genomes
#                    (normalize_taxonomy.py --curated). Default: downloaded from PopSeq $POPSEQ_REF (default main)
#                    into the build folder by the index build scripts; its sha256 goes into the taxonomy note.
#   POPSEQ_ASSEMBLIES, POPSEQ_SUPPRESSED  PopSeq catalog/kingdom/fungi_assemblies.csv.gz (with NCBI's atypical flag) and
#                    catalog/labels/suppressed_assemblies.csv.gz for the reference gate (scripts/reference_gate.py, #303).
#                    Default: downloaded from PopSeq $POPSEQ_REF by the index build scripts.
#   GMG_REPO         the git checkout on the HPCC (clone with `gh repo clone stajichlab/GmG ~/projects/GmG`; update with `git pull`)
export GMG_SHARED_RUNS=${GMG_SHARED_RUNS:-/bigdata/stajichlab/shared/projects/GmG_runs}
export GR=${GR:-$GMG_SHARED_RUNS}
export GMG=$GR/bin/gmg   # follows GR (not taken from the environment, so a stale GMG from an earlier GR cannot leak in)
export BFD_GENOMES=${BFD_GENOMES:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input_clean_genomes}
export GMG_REPO=${GMG_REPO:-$HOME/projects/GmG}
export GMG_PARTITION=${GMG_PARTITION:-stajichlab}
export POPSEQ_REF=${POPSEQ_REF:-main}

# popseq_file DIR PATH: download PopSeq's PATH (at $POPSEQ_REF) into DIR and print the local path; fails if the download fails
popseq_file() {
    local out="$1/$(basename "$2")"
    curl -sfL -o "$out" "https://raw.githubusercontent.com/stajichlab/PopSeq/$POPSEQ_REF/$2" && echo "$out"
}
# reference_gate DIR META OUT_EXCLUDED [extra args]: run scripts/reference_gate.py with the PopSeq tables (downloaded into DIR
# unless POPSEQ_ASSEMBLIES / POPSEQ_SUPPRESSED are set); exits non-zero when the PopSeq table lacks the atypical flag
reference_gate() {
    local d="$1" meta="$2" out="$3"; shift 3
    local asm=${POPSEQ_ASSEMBLIES:-$(popseq_file "$d" catalog/kingdom/fungi_assemblies.csv.gz)}
    local sup=${POPSEQ_SUPPRESSED:-$(popseq_file "$d" catalog/labels/suppressed_assemblies.csv.gz)}
    [ -s "$asm" ] && [ -s "$sup" ] || { echo "reference_gate: PopSeq tables missing" >&2; return 2; }
    python3 "$GMG_REPO/scripts/reference_gate.py" "$meta" "$asm" "$sup" "$out" --policy "$GMG_REPO/data/reference_gate_policy.tsv" \
        --rescued "$GMG_REPO/data/reference_gate_rescue.tsv" "$@"
}
# popseq_labels DIR: print the path of PopSeq's assembly_labels.csv.gz, downloading it into DIR unless POPSEQ_LABELS is set
popseq_labels() {
    if [ -n "${POPSEQ_LABELS:-}" ]; then echo "$POPSEQ_LABELS"; return; fi
    curl -sfL -o "$1/assembly_labels.csv.gz" \
        "https://raw.githubusercontent.com/stajichlab/PopSeq/$POPSEQ_REF/catalog/labels/assembly_labels.csv.gz" && echo "$1/assembly_labels.csv.gz"
}
if [ "$GR" = "$GMG_SHARED_RUNS" ] && [ -z "${GMG_QUIET:-}" ]; then
    echo "gmg env: GR=$GR is the shared group folder; set GR=\$HOME/projects/GmG/runs/<what> for one-off runs (GMG_QUIET=1 hides this)" >&2
fi
