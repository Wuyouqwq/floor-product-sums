# Historical reports and original calculations

See [Conjectures and results](../conjectures-and-results.md) for current conclusions. To compute minimum sums and counts, or to check the proofs over the reals, see the [reproduction guide](README.md). This page explains how to trace early claims, check the old table and recover original records.

| Available files | What they let you check |
|---|---|
| The [report index](docs/report-index.json) in the reading package | Search the summaries, original status labels and filenames of 156 reports. |
| A local copy of `存档/` in the project root | Use the paths in the index to find the original articles and code in the appropriate archive. |
| A local copy of `lab/data/catalog.json` with the corresponding `lab/data/objects/` | Read records by their original names, compare the old table and check the archive. |

The last two items are optional local resources excluded from the reading package. The report archives and computational data are stored separately and support different checks. The figures below come from the reorganization records. The large historical enumerations were not all rerun.

## Search the index first

From the project root run `cd lab` once. If you are already in `lab/`, paste the following commands directly. Use Python 3.11 or later with assertions enabled. Index queries use only the standard library.

~~~powershell
python -B -X utf8 -m math_ai results fixed_n5
python -B -X utf8 -m math_ai list fixed_n3
~~~

The first command lists matching reports. Add `--json` for fields such as the original path. The [offline reader](../reader.html#archive) also filters by topic. The index records conclusions as originally stated. Some conjectures were later disproved. The second command searches runnable modules. Substitute other keywords as needed.

The field `path` is relative to the archive of original reports. The entries in `supporting_artifacts` retain their historical paths. The original binaries for three `.exe` files in records 37, 38 and 126 are no longer available. Recompile from the corresponding `.cpp` files in the same directories. The resulting bytes may differ.

## Working with the original computational data

Check the catalog before exporting records. Paths below are relative to `lab/`. The prefixes `verify/…` and `frontier/…` refer to logical names in the catalog. The old prefix `research/` is optional. Objects on disk are named by hash, and several records may share one object.

~~~powershell
python -B -X utf8 -m math_ai data summary
python -B -X utf8 -m math_ai data list "verify/fixed_n5*platform*" --limit 8
python -B -X utf8 -m math_ai data export verify/fixed_n5_complete_step_classification_audit.json runs/five-term-plateaus.json
~~~

The first command checks only the catalog and object sizes. At reorganization there were 5,375 names, totaling 57,884,379,731 original bytes and 4,044,363,024 bytes of compressed objects. The second command should match 17 entries and display the first eight. The third writes a JSON file with a `platforms` field to the specified location. By default it refuses to overwrite an existing file. If the catalog is missing, check whether the matching computational data are present in this copy.

### Finding evidence for a claim

| Question | Logical name in the original records | What to check |
|---|---|---|
| Which solutions did the early search find for $1\le M\le100$? | `verify/scaled_all_scores.jsonl` | Read `q` and `d` from `canonical_constructions[].source`. Each coordinate is $q_i/\sqrt d$, and each pair contributes $\lfloor q_i q_j/d\rfloor$ to $\Phi$. Expanding the lattice search yielded 197 solutions. The earlier `verify/results.json` omitted some. For unrestricted real coordinates see the [proof for $M\le381$](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md). |
| The 45 ties in consecutive minimum sums for at most five terms | `verify/fixed_n5_complete_step_classification_audit.json` | Check `platforms` against the [summary program](math_ai/certificates/fixed_n5_complete_step_classification_audit.py) for coverage. The other 42 strict inequalities also require individual verification. |
| Counts with at most six terms | `verify/fixed_n6_full_enum_1_29_audit.json` and `verify/fixed_n6_full_enum_31_32_audit.json` | The results for $M=30,33$ follow from neighboring targets. For $M=34,35$ see the [proof by hand](../02-fixed-dimension/dimensions-5-to-7.md). For $M=36$ see the [short program](../03-unrestricted-dimension/01-minimum-sum/targets-31-to-36.md). |
| Coverage of the old table for $M\le10^{12}$ | `frontier/merged_m1000000000000/final_compact/summary.json` and `final_frontier_states_compact.jsonl` in the same directory | The [large-table guide](../04-computations/corrections-through-one-trillion.md) explains interval queries. The [checking program](math_ai/frontier/audit_compact_frontier.py) verifies the objective $\Phi$ and sum $T$ of each construction. A feasible vector outside the table may still have a smaller sum. |

### Checking samples, comparing the old table or verifying every byte

Choose the command matching the check you need. The first includes tests requiring NumPy. Use an environment satisfying [pyproject.toml](pyproject.toml). Native regression tests require g++ with OpenMP support. Check `skipped` in the output to see which tests actually ran.

~~~powershell
python -B -X utf8 -m math_ai check
python -B -X utf8 -m math_ai.frontier.compare_unrestricted
python -B -X utf8 -m math_ai data verify
~~~

| Command | Expected result | Scope and limitations |
|---|---|---|
| `check` | The tests report `OK` and the JSON field `status` is `PASS`. A full archive check includes 30 stored samples, prefixes of 20 rows of original records and 226 external constructions. | The [regression checks](math_ai/checks.py) compare samples, selected originals and summaries. Agreement on the samples cannot establish correctness of the full table. |
| `compare_unrestricted` | The old table has 5,257,290 rows. The new formula gives 5,258,430 plateaus. At 1,141 targets the minimum sum is strictly below the old candidate. | The [row-by-row comparison](math_ai/frontier/compare_unrestricted.py) streams the full table and merges by coordinate sum. The formula depends on the [real-variable proof](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md). |
| `data verify` | All 5,375 names pass. Checking by object and recovery method gives 4,572 checks totaling 57,372,196,430 bytes. | Decompress or reconstruct each record and check its length and SHA-256. Different recovery methods are checked separately even when the bytes agree. There are 4,510 distinct content hashes. This verifies recovery of the original records only. |

Stream compressed JSONL through `open_input(name, "rb", archived=True)` in [workspace](math_ai/workspace.py), one line at a time, to prevent new output with the same name from hiding the original. The `data verify` command also streams derived tables.

**Check available disk space.** Tools that require a physical file path or memory mapping call `input_path`. This can restore an entire record under `.cache/data/` even for a query of only a few rows. At reorganization the largest JSONL file was about 7.19 GB, the largest nine-dimensional binary about 5.29 GB and the largest derived CSV about 1.96 GB.

### Rerunning historical experiments

The [command-line tool](math_ai/__main__.py) uses `run` to separate new experiments from archived originals. Start with the [three-dimensional scan that needs no historical data](README.md). For other historical modules, obtain the matching catalog and data objects, find the module using `python -m math_ai list KEYWORD` and check its inputs and arguments. Compilation caches live under `build/`. The command `build all` only covers the C++ programs and main Rust program in the [source mapping](math_ai/source_map.json). Independent articles specify their own compilation options.

### Historical certificates for seven terms

The [seven-term inequality and its equality cases](../02-fixed-dimension/adjacent-equalities-in-dimension-7.md) now have a proof by hand for all parameters. Reports 34–40 and 56 preserve the earlier conclusions. The 15 Python files and three C++ files used for parameter-specific checks and exploration are available only in the archives made before reorganization. The shared algorithms and historical computation records remain available.

To trace $K=41$, unpack `存档/整理前的文稿和计算代码.zip` into a separate empty directory. Enter the directory that directly contains `math_ai/`, `native/` and `data/catalog.json`. With Python 3.11 or later and NumPy, run

~~~powershell
python -B -X utf8 -m math_ai run theory.fixed_n7_k41_certificate
~~~

The catalog in this archive embeds the 25 records for these experiments. During reorganization the command above was rerun in an isolated directory. Its last line was `PASS`. The resulting `fixed_n7_k41_certificate.json` was 9,288 bytes and matched the recorded SHA-256. The output `next_open_representative=44` identified the next case to check at that time. The proof for all parameters now covers it.

## Storage and recovery of historical data

The reorganization preserved logical names, original byte counts, modification times and SHA-256 hashes. The following recovery notes are for maintainers with a full local copy.

- The 2,120 scattered checkpoints were consolidated into ten reports. Of these checkpoints, 403 already had aliases. Seven expensive nine-dimensional binary results remain losslessly compressed. Short prefixes, pairing lists and some derived tables are recovered by the original rules.
- A total of 307 outputs are now reconstructed on demand. The original summaries supply 170 per-target results, 15 stage prefixes and 22 row-by-row records. Integer grouping conditions regenerate the 100 four-dimensional filtering tables for $1\le M\le100$, totaling 61,592 rows. The 100 tables were checked separately after the change. All 307 outputs were compared byte for byte with the originals. Removing 281 embedded copies and 26 unreferenced compressed objects reduced the object count from 371 to 345.

The following paths are relative to the **project root**. Check the version date before consulting an early manuscript.

| Local archive | Contents |
|---|---|
| `存档/2026-09/original-code-and-reports-20260929.zip` and `存档/整理前的文稿和计算代码.zip` | The 156 original reports, contemporary code and earlier edited versions |
| `存档/2026-12-26_目录重构前.zip` | Earlier articles, handbook, catalog, reader code, tests and the 26 removed compressed objects |
| `存档/2026-12-26_全体实数研究前.zip` and `存档/2026-12-27_三种大小新定理前.zip` | Research articles and source code from the respective stages |
| `存档/2026-12-27_同行阅读版整理前.zip` | Articles, programs, index and reader before the six topic directories, combined proofs and reader redesign. The database and older archives are stored separately. |
| `存档/2026-12-27_数学表述重写前.zip` | The reading package before the introduction and filenames were revised. Use this archive to trace articles by their earlier paths. |
| `存档/2026-12-27_取整乘积极值问题_中文阅读版.zip` | Complete Chinese edition immediately before the English edition, including the PDF, offline reader, articles and reproduction code. |

The archive made before directory reorganization is an incremental backup. Recovery also requires the 345 objects retained after reorganization. Supply them in a separate copy, then restore the matching reader code and catalog together. Avoid overwriting the current catalog in isolation.
