"""Describe Figure 1 and Figure 2 overlap after both forecasts are released.

Exact comparisons are multiset intersections. Scaling is a diagnostic using
median ratios at each shared age, followed by one-to-one sorted matching.
Coincidences alone do not establish identity.
"""
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent


def read(name):
    with gzip.open(HERE / name, "rt", newline="") as f:
        return list(csv.DictReader(f))


def valid(rows):
    return [(float(r["age_h"]), float(r["protein_au"])) for r in rows
            if r["age_h"] != "" and r["protein_au"] != ""]


def matches(a, b):
    return sum((Counter(a) & Counter(b)).values())


def by_age(rows):
    d = defaultdict(list)
    for age, size in rows:
        if size > 0:
            d[age].append(size)
    return {age: sorted(v) for age, v in d.items()}


def near_matches(a, b, scale, tolerance):
    """One-to-one matches by age, after multiplying B by scale."""
    count = 0
    for age in a.keys() & b.keys():
        x = a[age]
        y = [v * scale for v in b[age]]
        i = j = 0
        while i < len(x) and j < len(y):
            if abs(x[i] - y[j]) <= tolerance * max(x[i], y[j]):
                count += 1
                i += 1
                j += 1
            elif x[i] < y[j]:
                i += 1
            else:
                j += 1
    return count


def compare(a, b):
    aa, bb = by_age(a), by_age(b)
    ratios = [median(aa[t]) / median(bb[t]) for t in aa.keys() & bb.keys()]
    scale = median(ratios) if ratios else None
    result = dict(n_a=len(a), n_b=len(b), shared_age_values=len(aa.keys() & bb.keys()),
                  exact_age_size_matches=matches(a, b),
                  exact_size_matches=matches([v for _, v in a], [v for _, v in b]),
                  exact_same_row_order_matches=sum(x == y for x, y in zip(a, b)),
                  median_agewise_scale_b_to_a=scale)
    if scale is not None:
        for name, factor in (("unscaled", 1.), ("scaled", scale)):
            for tol in (1e-8, 1e-4, 1e-3):
                result[f"{name}_age_size_matches_rel_{tol:g}"] = near_matches(aa, bb, factor, tol)
    return result


def main():
    raw = read("hela_replicates.csv.gz")
    groups = {f"fig1_exp{i}": valid([r for r in raw if r["experiment"] == str(i)])
              for i in range(1, 5)}
    groups["fig2_t3"] = valid(read("hela_age.csv.gz"))
    support = {name: dict(rows=len(a), min_age_h=min(t for t, _ in a),
                          max_age_h=max(t for t, _ in a))
               for name, a in groups.items()}
    pairs = {a + "__" + b: compare(groups[a], groups[b]) for a, b in combinations(groups, 2)}
    result = dict(support=support, pairs=pairs,
                  note="Age-hour and protein fluorescence equality are descriptive. "
                       "Multiset matches do not prove cell identity. Scales use median ratios "
                       "of within-age medians; near matches are one-to-one at equal ages. "
                       "Different frame intervals can limit overlap. No source rows removed.")
    (HERE / "ginzberg_overlap.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
