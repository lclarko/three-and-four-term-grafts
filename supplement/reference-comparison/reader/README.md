# Graft reference comparison reader, edition 25

This companion checks the 533 selected three-product witnesses and the 950 selected four-product witnesses from manuscript edition 21 (the selected source recipes are unchanged since edition 19) against the directly reducible presentations in Perminov release v1.0. Three classes belong to both manuscript sets, giving 1,480 distinct target classes.

The reader reconstructs all 1,483 selected integer grafts from the original HKS archive, verifies the nonzero equal partial tensors and complete child tensors over the integers, checks signed presentation identifiers, and reduces the unchanged 23 terms modulo two. It recomputes the complete single-term and pair-sum binary rank signatures for every target and all 44,126 eligible external presentations. Three exact symmetry certificates prove the cross-set joins. Direct selected-child-to-external certificates prove every reported overlap. Every reported absence has a signature different from every eligible external presentation in its tier.

| Target set | Comparison formulas | Confirmed overlap | Certified absence | Unresolved |
| --- | --- | ---: | ---: | ---: |
| Three-product 533 | Ternary 21,585 | 28 | 505 | 0 |
| Three-product 533 | Integral 43,715 | 47 | 486 | 0 |
| Three-product 533 | Eligible 44,126 | 47 | 486 | 0 |
| Four-product 950 | Ternary 21,585 | 44 | 906 | 0 |
| Four-product 950 | Integral 43,715 | 61 | 889 | 0 |
| Four-product 950 | Eligible 44,126 | 62 | 888 | 0 |
| Deduplicated 1,480 | Ternary 21,585 | 72 | 1,408 | 0 |
| Deduplicated 1,480 | Integral 43,715 | 108 | 1,372 | 0 |
| Deduplicated 1,480 | Eligible 44,126 | 109 | 1,371 | 0 |

The integral tier comprises 21,585 ternary and 22,130 additional integer presentations. The eligible tier additionally includes 411 rational presentations with odd reduced denominators. The remaining 17,903 rational presentations have even reduced denominators and require separate treatment. Formula counts count presentations. The comparison action is the manuscript's binary de Groote action with all three index bases in GL(3,2), term permutation and the six role symmetries, transposing all matrices for an odd role permutation. Output coefficients W are transposed to the cyclic factor Z before applying that action.

## Obtain the inputs

Keep the original compressed HKS archive intact. Its SHA-256 is `6f9d4e1755e84ea788583ebb73b9f15766c558354ce00e4f9951aa24245b1b63`. The reader checks that identity. With `--hells-bells` it computes signatures for the complete HKS archive and verifies the original integer tensors for the source parents used by the selected recipes. [HKS ASCII tables](http://www.algebra.uni-linz.ac.at/research/matrix-multiplication/schemes-tab.tgz)

Obtain a Git checkout of the external release with HEAD at commit `500c2942cf213d8506a9be76118d3c8d06ba5c05`, the v1.0 target. The importer checks HEAD with Git replacement objects disabled, enforces the release index digest, and authenticates the exact bytes it parses for the index and every formula against the pinned commit's regular JSON blobs. It also checks ring counts and agreement among the pinned tree, index and physical formula inventory. The release index SHA-256 is `aaf4a0ac23aad1575b684d59a497981fa28321d5c11d76763299c36008a70a54`. [Pinned Perminov release](https://github.com/dronperminov/rank23_3x3_dataset/tree/500c2942cf213d8506a9be76118d3c8d06ba5c05)

`import_release.py` extends the investigated JSON importer with source-byte authentication for the index and all 62,029 formulas, including those with even denominators. Its two small SMRT support files are bundled in `smrt/`. It uses the standard library and standard CPython 3.15.1. The importer verifies all 62,029 original characteristic-zero tensors exactly, including the even-denominator presentations, and checks each eligible binary reduction. It writes `inventory.jsonl`, `external.jsonl`, command provenance and a completion summary. Successful full reproduction gives `external.jsonl` SHA-256 `f55a073f6b0d0976c947c8babae75ed3148ea4544ebfdc9203e8de7e1129d17e`, which the headline checker authenticates before using it.

Use an explicit standard CPython 3.15.1 executable. From the extracted package directory, replace the executable and input paths in these commands and choose fresh output directories.

```sh
/path/to/python3.15 -E -S -B import_release.py --source /path/to/rank23_3x3_dataset --output /path/to/fresh-release-import --mode full --cpu-seconds 931 --wall-seconds 965
/path/to/python3.15 -E -S -B headline_check.py --hks /path/to/schemes-tab.tgz --external /path/to/fresh-release-import/external.jsonl --output /path/to/fresh-headline-check
```

The `-E -S` flags ignore Python environment settings and disable site initialization. The companion files provide the importer dependency locally. The headline checker itself supports Python 3.13 or newer. Its local qualification used standard CPython 3.15.1.

The checker writes a result for every target in each tier, an aggregate CSV table and a JSON receipt recording input hashes, checks and timings. It needs the original HKS input and the regenerated external import. The companion recipe tables and certificates are included in the package. Historical SQLite databases, complete comparison outputs, full matched-panel census replay and flip-distance searches are outside this reader's input dependencies.

## Reproduce the 526 reference-absent classes

Supply the original Hell's Bells `algorithms/hells_bells/333` directory in addition to the HKS archive and the authenticated external import. The reference reader recomputes its Git subtree from the original filenames and bytes and requires tree `702e796f9a2f10d699f6e062819da1e0f6e67b9a`, 15,316 files and 20,254,969 bytes. Obtain the directory from the pinned repository. [Hell's Bells source](https://github.com/werekorren/fmm_add_reduction/tree/4fb9b38f009f1ee24bab1f40f253902328184517/algorithms/hells_bells/333)

```sh
/path/to/python3.15 -E -S -B headline_check.py --hks /path/to/schemes-tab.tgz --hells-bells /path/to/algorithms/hells_bells/333 --external /path/to/fresh-release-import/external.jsonl --output /path/to/fresh-combined-check
```

This command reconstructs the same 1,483 recipes, verifies the three cross-set symmetry certificates, and requires 1,480 different full binary signatures. It recomputes the HKS and Hell's Bells signatures from original formulas. A child qualifies for `reference-absences.csv` only if its full signature differs from every signature in HKS, Hell's Bells, and the directly reducible Perminov comparison. Pairwise distinct full signatures are required again for the final 526 output representatives. Any unexpected signature equality fails verification.

| Membership in the generated 526-row list | Classes |
| --- | ---: |
| Three-product witnesses only | 483 |
| Four-product additions only | 40 |
| Both selected sets | 3 |
| Distinct union | 526 |

The three-product set supplies 486 qualifying classes. Of 48 four-product classes separated from both HKS and Hell's Bells, five have certified Perminov matches and 43 are also separated from Perminov. Three are already in the three-product set, so the four-product experiment contributes 40 further qualifying classes. The 1,371 figure in the table above concerns Perminov alone.

The generated CSV is sorted by `target_id`. Its columns are `target_id`, `sets`, `signature_sha256`, `three_child_TERM`, and `four_child_TERM`. The `sets` field contains space-separated `three533` and/or `four950`. `three_child_TERM` locates `expected_term` in `hks_witnesses.csv`. `four_child_TERM` locates `child_TERM` in `paths.csv`, whose row also identifies the class. Both tables give original receiver and donor file digests and zero-based exchanged slots. Shared classes have both recipe fields populated. Their literal children may differ, and the checked cross-set symmetry proves equivalence. The signature digest aids lookup. Verification compares the full signatures.

The command retains the nine Perminov table rows and all 4,440 class-and-tier decisions. `summary.json` additionally records the reference inputs, membership counts, distinctness check and CSV identity. A signature match to HKS or Hell's Bells leaves a target unseparated by this invariant. The 526 is a certified collection, without claiming an exhaustive absence classification of every target. Rational equivalence and alternative binary realizations of the 17,903 even-denominator presentations remain outside this comparison.

## Evidence and scope

The executed local check reconstructed 1,483 recipes using 1,022 original HKS sources and checked 44,126 external binary tensors. It verified 109 direct external symmetry certificates, totaling 67,689 scalar equations, and three cross-set symmetry certificates, totaling 1,863 scalar equations. All 4,440 class-and-tier statuses agreed with the completed full comparison. The first execution took 13.360 elapsed seconds and 13.347 CPU seconds. A fresh extraction is checked separately in the enclosing run.

The importer's original-tensor replay and the investigation's separate text-format audit support external source admission. This headline command rechecks imported binary tensors and signatures. Binary overlap with this release concerns these particular reductions and this declared action. Rational equivalence, global novelty and the manuscript's grafting and distance results have separate claim scopes.

`reader-manifest.json` binds the runtime files, source comparison and input identities. `headline-certificates.json.gz` contains the 1,480 class records, expected tier decisions, complete signature encodings and direct symmetry witnesses. The reader derives the selected child factors from original HKS source recipes. The local ZIP contains the runtime files, documentation and the draft's original `RIGHTS.md` notice. Raw HKS tables and external formula files remain separately obtained inputs.
