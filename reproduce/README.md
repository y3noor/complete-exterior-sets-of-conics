# Replaying the conic searches

## Main replay

Run these commands from the repository root with the
[prerequisites in the README](../README.md).

```sh
sh reproduce/replay.sh quick
sh reproduce/replay.sh full
```

Quick reruns eight exhaustive searches at six control orders
(`q = 7, 11, 19, 23, 27, 31`) and at `q = 43` and `q = 243`.
It also runs the structural checks. Full reruns all 285 target
searches and the six controls. Both modes compare the fresh searches
with the saved records and reconstruct and check the saved digests
of 273,979 maps at all 285 target orders.

The coverage verifier reads the completed search results and source
hashes from [extended/interval.json](extended/interval.json). The
driver reads solution digests from `fast_results.json`, and the
structural verifier uses the maps in the same file. The
[field records](field-record.csv) give the saved results by order.

The replay builds `extended/search` and writes fresh search JSON and a
CSV to `replay-output/`. Quick also refreshes
`revision3/structural_checks.json`.

## Reference checks

Run these commands from `reproduce/` with the prerequisites in the
[root README](../README.md). The commands write their JSON output to
`replay-output/`.

```sh
mkdir -p replay-output
c++ -O3 -std=c++17 solve_fast.cpp -o solve_fast
python3 run_fast.py --bound 343 --controls --output replay-output/fast.json
python3 verify_independently.py --through 131 --fields 27 --output replay-output/reference.json
python3 extended/verify_python.py --q 347 499 1019 1331 2011 2187 --output replay-output/degree-five.json
c++ -O3 -std=c++17 extended/search.cpp -o extended/search
python3 extended/run.py --q 2503 --no-triples --output replay-output/pair-only.json
python3 extended/audit_fields.py --q 243 343 1331 2187 --output replay-output/fields.json
```

- `fast_results.json` records the compatibility-only C++ search through
  order 343 and at the controls. The C++ driver compares results with
  the completed literal Python searches in `verification_results.json`.
  The independent checker uses the Python record as its baseline.
- `extended/python_crosschecks.json`, `extended/python_large_check.json`,
  and `revision3/python_new_interval_check.json` record the Python
  degree-five cross-checks of the main results. The C++ run at 2503
  with the degree-six test disabled is in `revision3/pair_only_boundary.json`.
  Its solution digest can be compared with the row for 2503 in
  `extended/interval.json`.
- `publication-audit/field-models.json` records the extension-field
  arithmetic audit. `revision3/structural_checks.json` records the
  character-moment and endpoint checks run by quick.
