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
#   GMG_REPO         the git checkout on the HPCC (clone with `gh repo clone stajichlab/GmG ~/projects/GmG`; update with `git pull`)
export GMG_SHARED_RUNS=${GMG_SHARED_RUNS:-/bigdata/stajichlab/shared/projects/GmG_runs}
export GR=${GR:-$GMG_SHARED_RUNS}
export GMG=$GR/bin/gmg   # follows GR (not taken from the environment, so a stale GMG from an earlier GR cannot leak in)
export BFD_GENOMES=${BFD_GENOMES:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input_clean_genomes}
export GMG_REPO=${GMG_REPO:-$HOME/projects/GmG}
export GMG_PARTITION=${GMG_PARTITION:-stajichlab}
if [ "$GR" = "$GMG_SHARED_RUNS" ] && [ -z "${GMG_QUIET:-}" ]; then
    echo "gmg env: GR=$GR is the shared group folder; set GR=\$HOME/projects/GmG/runs/<what> for one-off runs (GMG_QUIET=1 hides this)" >&2
fi
