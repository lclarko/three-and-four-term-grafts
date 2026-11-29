# Three- and four-term grafts of rank-23 schemes for 3 × 3 matrix multiplication

Companion verification code and certificates for Lane Clark's preprint, based on **supplement edition 25 · 26 November 2026**. The complete supplement contains the manuscript PDF and LaTeX source. [Edition 25 supplement](https://doi.org/10.5281/zenodo.24552190) · [Citation](CITATION.cff) · [Reuse and attribution](RIGHTS.md)

## Supported entry points

- Run `supplement/four/verify_quotient.py` to check a four-product integer graft whose binary endpoints are exactly five ordinary flips apart at rank 23, with all 23 products free and the paper's symmetries identified. [Distance command](#check-the-exact-distance-five-example) · [Distance notes](supplement/four/quotient.md)
- In `supplement/reference-comparison/reader/`, run `import_release.py` followed by `headline_check.py` to reproduce the 526 distinct binary classes absent from the pinned HKS and Hell's Bells collections and the 44,126 directly reducible presentations in Perminov v1.0. [Comparison commands](#reproduce-the-526-class-result)

The distance checker also uses the root `replay_witnesses.py` and `supplement/four/recount.py` as helpers. To use the standalone defaults of `replay_witnesses.py` or run `recount.py --hells-bells`, use the full supplement. It includes the historical inputs at the paths those commands expect, including `supplement/classes.csv.gz` for the recount. [Full edition 25 supplement](#full-edition-25-supplement)

The comparison reader includes two MIT-licensed verification files from Lane Clark's Scheme Morphology Research Toolkit (SMRT). Every required SMRT runtime file is bundled here. The reader's [attribution](supplement/reference-comparison/reader/ATTRIBUTION.md) and [manifest](supplement/reference-comparison/reader/reader-manifest.json) identify their source.

## Runtime and working directory

Run the commands from this repository's root. The distance reader requires Python 3.13 or newer and the standard library. The complete comparison requires Git, a Unix system, and **standard CPython 3.15.1**. This GIL-enabled build is the qualified reference interpreter for the full import, and the importer enforces its patch version and build type.

Use the absolute path to your CPython 3.15.1 executable in place of `/path/to/python3.15`. Check the executable before running the commands.

```sh
/path/to/python3.15 -I -B -c 'import platform, sys, sysconfig; print(sys.version); print(platform.python_implementation()); print("Py_GIL_DISABLED", sysconfig.get_config_var("Py_GIL_DISABLED"))'
```

Choose fresh output directories for each comparison run. The ignored `inputs/` and `outputs/` directories are suitable places for local downloads and results. Use absolute paths in the comparison commands because they change directory into the reader.

## Obtain the original inputs

The original formula collections are separate downloads from their authors. Their terms apply independently of this supplement's licenses. [Third-party terms](RIGHTS.md#original-formula-collections)

| Input | Required bytes or revision | Used by |
| --- | --- | --- |
| HKS `schemes-tab.tgz` | SHA-256 `6f9d4e1755e84ea788583ebb73b9f15766c558354ce00e4f9951aa24245b1b63` | Both checks |
| Hell's Bells `algorithms/hells_bells/333` | Commit `4fb9b38f009f1ee24bab1f40f253902328184517`, Git tree `702e796f9a2f10d699f6e062819da1e0f6e67b9a`, 15,316 files | Reference comparison |
| Perminov v1.0 Git checkout | HEAD `500c2942cf213d8506a9be76118d3c8d06ba5c05`, index SHA-256 `aaf4a0ac23aad1575b684d59a497981fa28321d5c11d76763299c36008a70a54` | Reference comparison |

Download the original HKS archive and keep its compressed bytes intact. Every checker that consumes it authenticates the archive. [HKS ASCII archive](http://www.algebra.uni-linz.ac.at/research/matrix-multiplication/schemes-tab.tgz) · [Authors' download page](http://www.algebra.uni-linz.ac.at/research/matrix-multiplication/about.html)

Extract the pinned Hell's Bells snapshot and pass the `algorithms/hells_bells/333` directory inside it. The reader authenticates the filenames and contents against the pinned Git subtree. [Hell's Bells snapshot](https://codeload.github.com/werekorren/fmm_add_reduction/tar.gz/4fb9b38f009f1ee24bab1f40f253902328184517) · [Pinned collection](https://github.com/werekorren/fmm_add_reduction/tree/4fb9b38f009f1ee24bab1f40f253902328184517/algorithms/hells_bells/333)

Obtain an actual Git checkout of Perminov v1.0. The importer uses Git objects to authenticate the release index and every formula file, including formulas with even denominators. A checkout of the release tag supplies the required Git metadata.

```sh
git clone --depth 1 --branch v1.0 https://github.com/dronperminov/rank23_3x3_dataset.git /path/to/rank23_3x3_dataset
git -C /path/to/rank23_3x3_dataset rev-parse HEAD
```

The last command must print `500c2942cf213d8506a9be76118d3c8d06ba5c05`. [Perminov paper](https://arxiv.org/abs/2611.31155v1) · [Pinned release](https://github.com/dronperminov/rank23_3x3_dataset/releases/tag/v1.0)

## Check the exact distance-five example

Read the [quotient-distance notes](supplement/four/quotient.md), then run this command from the repository root with the original HKS archive.

```sh
/path/to/python3.15 -I -B supplement/four/verify_quotient.py /path/to/schemes-tab.tgz
```

The command checks the integer grafts, replays the 950 saved upper paths, and exhausts both radius-two neighborhoods for the five exceptional pairs using all 23 products. It checks the binary tensor identities and the stated symmetry action. Its JSON receipt reports `status` as `PASS`, 950 records, and exceptional quotient distances five for four pairs and four for the remaining pair. To save the receipt, add `--output /path/to/fresh-quotient-receipt.json` with a fresh filename.

The leading recipe `54a0aa936eab` uses products 14, 17, 20, and 23 of receiver `i47w257c358i-000.tab` and donor `i32w263c369i-000.tab`, counting from one. The receiver and child neighborhoods have 65 and 61 states. Their 63 and 60 distinct pairs of integer invariants are disjoint, proving the lower bound five. The saved five flips attain it. In the receipt, each pair in `receiver_values` and `child_values` lists I1 first and I2 second.

The [21-state proof](supplement/four/proof.md) concerns the earlier `8d92b3a875f3` example with 19 products fixed. Its exact quotient distance with all products free is four. Its separate checker is also included.

```sh
/path/to/python3.15 -I -B supplement/four/verify_example.py /path/to/schemes-tab.tgz
```

## Reproduce the 526-class result

Read the [comparison instructions](supplement/reference-comparison/reader/README.md). With all three original inputs available, run the following sequence from the repository root. Replace the executable and input paths and choose fresh import and comparison output directories.

```sh
(
  cd supplement/reference-comparison/reader &&
  /path/to/python3.15 -E -S -B import_release.py --source /path/to/rank23_3x3_dataset --output /path/to/fresh-release-import --mode full --cpu-seconds 931 --wall-seconds 965 &&
  /path/to/python3.15 -E -S -B headline_check.py --hks /path/to/schemes-tab.tgz --hells-bells /path/to/algorithms/hells_bells/333 --external /path/to/fresh-release-import/external.jsonl --output /path/to/fresh-headline-check
)
```

The import command above allows 931 CPU seconds and 965 elapsed seconds. The comparison checker has fixed CPU limits of 240 seconds (soft) and 250 seconds (hard). Before checking each class, it also checks that fewer than 300 seconds have elapsed since the comparison started.

The importer verifies all 62,029 original rational tensors and admits 44,126 presentations for direct binary comparison. Successful full import produces `external.jsonl` with SHA-256 `f55a073f6b0d0976c947c8babae75ed3148ea4544ebfdc9203e8de7e1129d17e`. It also writes `inventory.jsonl`, `command.json`, and `summary.json`.

The comparison reconstructs 1,483 grafts from original HKS sources, recomputes full signatures, and checks the positive transformations and three cross-set identifications. It writes `results.jsonl`, `table.csv`, `summary.json`, and `reference-absences.csv`. Expect 526 data rows in `reference-absences.csv`, with 483 three-product-only classes, 40 four-product-only classes, and three shared classes. Its SHA-256 is `b0338435d24c780240a525918ed76e5aded8f7bb62f1c76ded0fcda8f172432d`.

Each output row links to the recipes in the reader's `hks_witnesses.csv` and `paths.csv`. Distinctness and absence use the full signatures. This result is a certified witness collection under the paper's binary symmetry action against the three pinned references. The comparison's scope includes Perminov's 44,126 directly reducible presentations. The remaining 17,903 rational presentations have even reduced denominators.

Keep the comparison reader's files together. Its manifest authenticates the companion code, data, citation, and documentation. The repeated helper files and recipe tables preserve those bindings.

## Public verification workflow

The [edition 25 workflow](.github/workflows/verify-edition-25.yml) can be run manually from GitHub's Actions tab after the repository and `edition-25` tag are created. It fetches the pinned original inputs and runs both checks with standard CPython 3.15.1 on Ubuntu. The workflow requires its checked commit to match the `edition-25` tag and records the commit, input identities, and verdicts.

On success, the workflow uploads five files in the `edition-25-verification-receipts` artifact for 90 days.

- `headline/reference-absences.csv` lists the 526 classes and their construction references.
- `receipts/quotient-receipt.json` and `receipts/reference-comparison-summary.json` record the results of the two checks.
- `release-import/summary.json` and `release-import/command.json` record the counts of verified and eligible formulas, the source revision, the command, and the runtime.

Attach the artifact to the GitHub release with a link to the successful run for long-term access. To build a source ZIP from the tagged files, use `git archive --format=zip --prefix=three-and-four-term-grafts/ -o /path/to/three-and-four-term-grafts.zip edition-25`.

## Full edition 25 supplement

Download `clark-three-and-four-term-grafts-supplement.zip` from the version-specific record. Its SHA-256 is `1cc0839f77e2074ff9ddd830954474a1fef22455908df44b82944ccf5c3f9878` and its size is 43,348,386 bytes. [Edition 25 download record](https://doi.org/10.5281/zenodo.24552190)

Extract the ZIP into a separate directory, enter `clark-three-and-four-term-grafts-supplement/`, and follow its original `README.md`. The archive includes `manuscript.pdf`, `manuscript.tex`, the complete retained matched-panel partition check from 6,699 to 7,649 classes, the historical inventory recount and recipes, the three-product flip audit, and the mixed-parent selection replay. It also supplies the original comparison notes and 15-row table. Its original directory layout supports those reader procedures.

The source recipes, data, and verification programs here come from that edition. This repository expands the archived comparison reader at `supplement/reference-comparison/reader/`, adapts navigation for the compact layout, and updates the citations and collection credits.

## Reuse and citation

Please cite the paper and identify supplement edition 25 when using these materials. The [citation file](CITATION.cff) gives the supplement DOI.

The verification scripts and supporting Python modules are offered under MIT. Lane Clark's original supplement documentation and research data are licensed under CC BY 4.0 to the extent of his rights. The manuscript and its LaTeX source have their separate status described in the rights notice. Third-party formula collections retain their own terms. [Reuse and attribution](RIGHTS.md)
