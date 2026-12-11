# Data bundles

The inputs, the published programs' recorded outputs and the truth files are too large for
the repository.  They live in object storage as four sets of archives, each with a manifest
(`MANIFEST.tsv`: archive, bytes, SHA-256, number of files).

| bundle | prefix | unpack into | who may read it |
|---|---|---|---|
| `public` | `<location>/public/` | `model/` | the model under test |
| `hidden` | `<location>/hidden/` | the judging copy of `model/` (on top of `public`) | the judging copy |
| `calibration` | `<location>/calibration/` | anywhere | used with the judging copy |
| `tools` | `<location>/tools/` | `model/` (the files land in `model/tools/`) | the model (sources and binaries of the published programs, as benchmarked) |

`<location>`: `https://falconer-eval.s3.amazonaws.com` (the same files as
`s3://falconer-eval`, region us-east-1).  The bucket is readable by anyone without an
account; `fetch.sh` needs only `curl` for the `https://` form.

```bash
L=https://falconer-eval.s3.amazonaws.com
data/fetch.sh $L public /sandbox/model          # what the model gets
data/fetch.sh $L tools  /sandbox/model          # the published programs, into model/tools/ (optional)
data/fetch.sh $L public /judge/model            # the judging copy ...
data/fetch.sh $L hidden /judge/model            # ... plus the held-out sets
S3_OPTS=--no-sign-request data/fetch.sh s3://falconer-eval public /sandbox/model   # same, with the aws client
```

**The whole bucket is public, the `hidden/` and `calibration/` prefixes included.**  That
is intended: the evaluation is open book (top-level README).  The held-out sets are kept
out of the model's working copy so that developing on them is a deliberate act and so that
a submission's `run.sh` cannot read answers by accident, not because they are secret.

## What goes where

`make_bundles.sh` classifies every file of the evaluation directory (first match wins):

1. **excluded** (`exclude_patterns.txt`): superseded recordings, trial outputs, caches.
2. **hidden** (`hidden_patterns.txt`): everything of the held-out sets - `test`, and for
   task 08 `survival_test` and `survival_cohort` - inputs, the published programs' outputs,
   truth; plus held-out inputs whose names do not contain "test".
3. **calibration** (`calibration_patterns.txt`): the calibration solution's recorded outputs
   and scores (`expected/<set>/ours.t1`, `ours.t8`) and its converted input files.
4. **public**: the rest - inputs of `dev` and `multi`, reference panels shared by all sets,
   `expected/{dev,multi}/reference`, `truth/{dev,multi}`.

Run it in `plan` mode first and read the per-directory summary; a held-out file that is
not caught by a pattern would be handed to the model.

```bash
data/make_bundles.sh /path/to/eval /path/to/bundles plan      # review
data/make_bundles.sh /path/to/eval /path/to/bundles build     # archives + manifests
data/upload.sh /path/to/bundles s3://<bucket>/<prefix>
```

After recording one task again, rebuild only its archives (the other archives and their
checksums stay as they are):

```bash
ONLY=tasks/02_ldsc_regression data/make_bundles.sh /path/to/eval /path/to/bundles build
```

## Where the data come from

All inputs are public or simulated: 1000 Genomes Project genotypes (the European reference
panels distributed with LDSC and FUSION), LD Score regression reference files, the
CommonMind Consortium TWAS weight panel distributed with FUSION, a published
prostate-cancer GWAS (summary statistics), the Westra blood eQTL summary data distributed
with SMR, the PoPS gene features, MAGMA's gene locations, and phenotypes, expression and
GWAS simulated on those genotypes with the scripts in each task directory.  No
individual-level data other than the public 1000 Genomes panel is included.

The `tools` bundle redistributes third-party programs for convenience.  Check each
program's licence before passing it on outside the evaluation (several are GPL; MAGMA and
SMR are distributed as binaries by their authors).

The calibration solution's runs on the held-out sets are in the `hidden` bundle (their paths
contain the set name); `selfcheck.sh` looks in both places.

## Papers

`<location>/papers/` holds copies of nine of the tasks' reference papers (authors'
manuscripts from PubMed Central: full text, and PDF and supplement where offered) for the
people running this evaluation.  It is not one of the bundles and `fetch.sh` does not
download it; `model/papers/README.md` links each file.

## Tasks 01, 05 and 15

The bundles were built when the package had fifteen tasks.  The archives of the three
tasks that were dropped (`tasks_01_ldscore*`, `tasks_05_twas_weights*`, `tasks_15_pops*` and
`data_pops*`) are still in the bucket and are unpacked by `fetch.sh`; nothing uses them,
and `selfcheck.sh` skips them.  The input data of tasks 01 and 05 share archives with tasks
02 and 06 and stay.

## Status

Bundles built and validated (`evaluator/VALIDATION.md`): 85 archives, 8.35 GB
(public 3.73 GB, hidden 2.82 GB, calibration 1.52 GB, tools 0.29 GB).  All task archives
were rebuilt on 2026-12-02 (task 02 recorded again; `score.json` of every run written with
the current scoring rules; empty `score.err` files left out); the data and tools archives
are as first built.  Uploaded to `s3://falconer-eval` on 2026-12-03 (93 objects);
every archive was then downloaded without credentials and its SHA-256 compared with the
manifest (85 of 85 identical), and the tools bundle was unpacked with `fetch.sh` through the
`https://` route.
