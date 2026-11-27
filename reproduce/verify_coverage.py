"""Check coverage and reconstruct the recorded standard solution digests."""
import argparse
import csv
import hashlib
import json
from math import isqrt
from pathlib import Path

from solve import FiniteField, orders_up_to

ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "extended/interval.json"
CONTROLS = {7, 11, 19, 23, 27, 31}


def reconstructed_digest(q, modulus):
    if modulus is None:
        squares = sorted({a * a % q for a in range(1, q)})
        inverse_squares = [pow(a, -1, q) for a in squares]
        nonsquares = sorted(set(range(1, q)) - set(squares))
        maps = ([n * a % q for a in inverse_squares] for n in nonsquares)
    else:
        field = FiniteField(q)
        assert field.modulus == modulus
        squares, nonsquares = field.A, field.B
        maps = ([field.mul[n][field.inverse[a]] for a in squares] for n in nonsquares)
    # The assignments sort by their first entry, the image of 1.
    digest = hashlib.sha256(b"[")
    canonical = None
    for i, row in enumerate(maps):
        if i == 0:
            canonical = row
        if i:
            digest.update(b",")
        digest.update(json.dumps(row, separators=(",", ":")).encode())
    digest.update(b"]")
    return digest.hexdigest(), squares, nonsquares, canonical

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replays", nargs="*", type=Path)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    orders = {q for q in orders_up_to(4095) if q > 31}
    is_prime = [False, False] + [True] * 4094
    for p in range(2, isqrt(4095) + 1):
        if is_prime[p]:
            for multiple in range(p*p, 4096, p):
                is_prime[multiple] = False
    factorizations = {}
    for p in range(3, 4096, 2):
        if is_prime[p]:
            power, exponent = p, 1
            while power < 4096:
                if power > 31 and power % 4 == 3:
                    factorizations[power] = (p, exponent)
                power *= p
                exponent += 1
    assert set(factorizations) == orders
    report = json.loads(REPORT.read_text())
    source_paths = {
        "solve.py": ROOT / "solve.py",
        "run.py": REPORT.parent / "run.py",
        "search.cpp": REPORT.parent / "search.cpp",
    }
    assert report["source_sha256"] == {
        name: hashlib.sha256(path.read_bytes()).hexdigest()
        for name, path in source_paths.items()
    }
    saved = {row["q"]: row for row in report["results"]}
    assert len(saved) == len(report["results"])
    assert saved.keys() == orders | CONTROLS
    published = {q: saved[q] for q in orders}
    assert len(orders) == 285
    assert sum(q < 131 for q in orders) == 10
    assert sum(row["admissible_maps"] for row in published.values()) == 273979
    assert {q for q, (p, h) in factorizations.items() if h > 1} == {243,343,1331,2187}

    replayed = {}
    for path in args.replays:
        for row in json.loads(path.read_text())["results"]:
            q = row["q"]
            baseline = saved[q]
            for key in ("p", "h", "modulus_low_to_high", "canonical_maps",
                        "admissible_maps", "standard_maps", "nonstandard_maps",
                        "canonical_solutions_on_squares", "solution_sha256",
                        "nodes", "prunes", "nodes_by_depth"):
                assert row[key] == baseline[key], (q, key)
            replayed[q] = (row, path.as_posix())
    for q, row in sorted(published.items()):
        assert (row["p"], row["h"]) == factorizations[q]
        digest, squares, nonsquares, canonical = reconstructed_digest(q, row["modulus_low_to_high"])
        assert row["canonical_solutions_on_squares"] == [canonical], q
        assert row["admissible_maps"] == row["standard_maps"] == len(nonsquares), q
        assert row["nonstandard_maps"] == 0 and row["canonical_maps"] == 1, q
        assert row["square_labels"] == squares and row["standard_parameters"] == nonsquares, q
        assert row["solution_sha256"] == digest, q
    if args.csv:
        fields = ("q", "p", "h", "modulus_low_to_high", "canonical_maps",
                  "admissible_maps", "standard_maps", "nonstandard_maps", "nodes",
                  "solution_sha256", "root_branches")
        with args.csv.open("w", newline="") as output:
            writer = csv.writer(output)
            writer.writerow((*fields, "roots_rejected_by_six_row_test", "field_model", "search_status", "search_record"))
            for q, row in sorted(published.items()):
                if q in replayed:
                    row, source = replayed[q]
                    status = "new replay"
                else:
                    source, status = REPORT.relative_to(ROOT).as_posix(), "saved completed run"
                model = "prime residues" if row["h"] == 1 else "polynomial quotient"
                writer.writerow([row[key] for key in fields] + [row["prunes"]["probe"], model, status, source])
    print(f"Reconstructed and digest-checked {len(orders)} field orders and "
          f"{sum(row['admissible_maps'] for row in published.values()):,} maps.")
    if replayed:
        print(f"Compared {len(replayed)} fresh exhaustive searches with the saved records.")

if __name__ == "__main__":
    main()
