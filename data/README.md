# Data bundles

The inputs, the published programs' recorded outputs and the truth files are too large for
the repository.  They live in object storage as four sets of archives, each with a manifest
(`MANIFEST.tsv`: archive, bytes, SHA-256, number of files).

| bundle | prefix | unpack into | who may read it |
|---|---|---|---|
| `public` | `<location>/public/` | `model/` | the model under test |
| `hidden` | `<location>/hidden/` | a private copy of `model/` (on top of `public`) | evaluator only |
| `calibration` | `<location>/calibration/` | anywhere | evaluator only |
| `tools` | `<location>/tools/` | `model/tools/` | the model (sources and binaries of the published programs, as benchmarked) |

`<location>`: **not uploaded yet** (see the status line at the end of this file).

```bash
data/fetch.sh s3://<bucket>/<prefix> public /sandbox/model          # what the model gets
data/fetch.sh s3://<bucket>/<prefix> public /judge/model            # the judging copy ...
data/fetch.sh s3://<bucket>/<prefix> hidden /judge/model            # ... plus the held-out sets
```

Give the `hidden/` and `calibration/` prefixes their own access policy: the credentials used
inside the model's sandbox must not be able to read them.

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

## Status

Bundles built and validated (`evaluator/VALIDATION.md`): 85 archives, 8.35 GB
(public 3.73 GB, hidden 2.82 GB, calibration 1.52 GB, tools 0.29 GB).  All task archives
were rebuilt on 2026-12-02 (task 02 recorded again; `score.json` of every run written with
the current scoring rules; empty `score.err` files left out); the data and tools archives
are as first built.  Uploaded: no.
