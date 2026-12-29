# Releasing GmG

Code releases are tags `vX.Y.Z`; reference indexes are separate releases (`index-YYYY.MM[.N]`, see [index-distribution.md](index-distribution.md)).

## A code release

1. A PR "Prepare vX.Y.Z". Every file that carries the version, to change together:
   * `Cargo.toml` (the workspace version), `crates/gmg-py/Cargo.toml` and `crates/gmg-py/pyproject.toml`. The three must be equal: `pypi.yml` refuses a tag that differs from `pyproject.toml`;
   * the lockfiles (`cargo build`, and `cargo metadata --manifest-path crates/gmg-py/Cargo.toml`);
   * `CITATION.cff` (`version`; add `date-released` when the tag is made);
   * the install snippet in `README.md` (`V=vX.Y.Z`);
   * `CHANGELOG.md`: a section `## vX.Y.Z (date)`, replacing `## Unreleased`, with the date of the tag, not of the PR.
   After the regression run, regenerate the numbers page from the reports with `python3 scripts/make_numbers_table.py` (`docs/numbers.md`; its test fails until the page matches the reports). Then check the figures quoted in `docs/limitations.md` with `python3 scripts/check_limitations_figures.py`: each is listed with its report, and the check fails when the prose or the report changes alone. Edit the prose, and add the new figure to the list, when it moves.
   `scripts/release_checks/` and `docs/limitations.md` name the binary and index behind each published number: if the release changes calls, re-measure (see the regression run in #228) and say so in the changelog.
2. Wait for every check on the PR, then merge it. Then wait for the **Golden panel** run that the merge starts on `main` to pass.
   The GitHub release and the PyPI upload are gated on it (#230): their `golden-gate` job fails unless `golden.yml` already passed on the exact commit the tag points at.
   A tag on a commit without such a run (a release branch, or a `main` commit that touched none of golden's paths): run it first,
   `gh workflow run golden.yml --ref vX.Y.Z`, and when it passes re-run the failed jobs of Release and PyPI.
2a. **Validation regression (#228).** Before tagging, run the fixed regression with the previous release's binary and the candidate, against the same pinned index: the RefSeq truth set (leave-one-out), 100,000 reads of the 558 *Coccidioides* read sets, and the 1,257 post-freeze assemblies. `scripts/release_checks/release_regression.sh` does the work; `release_regression.sbatch` runs it on the HPCC in three stages (`sets`, then a `batch` array of 51 post-freeze batches, then `compare`). Use a run folder of your own (for example `~/projects/GmG/bench/<id>_release_regression`), not the shared group folder. The result is `compare.md` in that folder: precision and called share per rank for each set, and every query whose call changed, with the cause of each change.
   The rule: if a row of `docs/limitations.md` moves by more than 1 point of precision or 2 points of called share, if a query's cause is not one of the expected changes listed in the release notes, or if `compare.md` prints `TRIGGER` (a calibration rule fired, `docs/recalibration.md`), update `docs/limitations.md` and `reports/validation/` before tagging. Name the binary version in every row you change, and in the page header.
3. From `main`: `git tag vX.Y.Z && git push origin vX.Y.Z`. This starts:
   * **Release** (`release.yml`): binaries (linux-64, osx-arm64), the wasm package, the image `ghcr.io/stajichlab/gmg:X.Y.Z` and `:latest`, and the GitHub release with its checksums.
     "Run workflow" by hand is a dry run that publishes nothing.
   * **PyPI** (`pypi.yml`): wheels for Linux x86_64, Linux aarch64 and macOS arm64 (smoke-tested in a clean venv), then the upload. The upload job waits in the `pypi` environment
     until a required reviewer approves it: Actions → the run → **Review deployments** → tick `pypi` → **Approve and deploy**.
4. Check: the GitHub release has the six assets; <https://pypi.org/project/guess-my-genome/> lists the version with three wheels; a clean `pip install guess-my-genome` imports `gmg` at the new version.
5. If a tagged version needs a fix, make a new patch version. Neither PyPI nor the tag history reuses a version number.

The Pages site (`pages.yml`) and the `:edge` image follow `main` and are not part of a release.

## PyPI: one-time setup (already done for `guess-my-genome`)

Trusted publishing: no API token is stored anywhere.

1. A PyPI account with two-factor authentication.
2. pypi.org → Account settings → Publishing → **Add a new pending publisher**: project `guess-my-genome`, owner `stajichlab`, repository `GmG`, workflow `pypi.yml`, environment `pypi`.
   The first upload creates the project. The workflow file name and the environment name must match exactly.
3. GitHub → Settings → Environments → `pypi` (add yourself as a required reviewer so every publish needs a click).
4. Optional rehearsal on TestPyPI (a separate account and publisher at test.pypi.org with environment `testpypi`): Actions → PyPI → Run workflow → tick "also publish to TestPyPI".

Wheels only: there is no source distribution, because the build reads `data/thresholds/*.json` from outside the crate and an sdist built by maturin does not contain them. Other platforms get "no matching distribution".
To add Intel Macs or Windows, add a row to the `wheels` matrix in `pypi.yml`.
The name `gmg` on PyPI belongs to an unrelated project, hence the distribution name `guess-my-genome` (the import name stays `gmg`).
