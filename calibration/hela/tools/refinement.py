"""Compare complete paired solves at two tolerances without refitting.

Run from a fresh directory containing the two replay folders, or pass
their paths explicitly. Results remain separate from the evidence ledger.
"""

from argparse import ArgumentParser
from collections import defaultdict
import json
from pathlib import Path
from ..measures import OUT, read, digest, write, write_json


def matches(label, a, b, units):
    scores = []
    if not (
        a["signature"] == b["signature"]
        and a["files"] == b["files"]
        and a["jobs"] == b["jobs"]
        and a["versions"] == b["versions"]
        and a["rtol"] > b["rtol"]
    ):
        raise ValueError("Expected the same inputs and environment at a tighter tolerance")
    for key, v in a["scores"].items():
        w = b["scores"][key]
        delta = []
        for p, q in zip(v["points"], w["points"], strict=True):
            if not all(
                p[f] == q[f]
                for f in ("series", "label", "x", "observed", "use", "halfwidth", "reference")
            ):
                raise ValueError(f"Changed observations at {key}")
            if p["use"]:
                delta.append(abs(p["predicted"] - q["predicted"]))
        scores.append(
            dict(
                run=label,
                key=key,
                n=len(delta),
                unit=units[key],
                default_mae=v["current"],
                tight_mae=w["current"],
                change=w["current"] - v["current"],
                max_abs_change_in_prediction=max(delta),
                prediction_unit=v["unit"],
                reference_mae=v["reference"],
                reference_comparison_reversed=(v["current"] - v["reference"])
                * (w["current"] - w["reference"])
                < 0,
            )
        )
    return scores


def extremes(label, a, b):
    def grouped(data):
        d = defaultdict(list)
        for r in data["balances"]:
            d[r["quantity"]].append(r)
        return d

    result = []
    x, y = grouped(a), grouped(b)
    if x.keys() != y.keys():
        raise ValueError("Different balance columns")
    for k, rows in x.items():
        op = min if rows[0]["extremum"] == "minimum" else max
        u, v = (op(vals, key=lambda r: r["value"]) for vals in (rows, y[k]))
        result.append(
            dict(
                run=label,
                quantity=k,
                extremum=u["extremum"],
                default=u["value"],
                default_assay=u["assay"],
                default_case=u["condition"],
                tight=v["value"],
                tight_assay=v["assay"],
                tight_case=v["condition"],
            )
        )
    return result


def compare(default, tight, dest):
    def load(root):
        return [json.loads((root / p).read_text()) for p in ("replay.json", "shared/replay.json")]

    a, b = load(default), load(tight)
    units = {r["key"]: r["unit"] for r in read(default / "scores.csv")}
    scores = []
    balances = []
    for label, c, d in zip(("study", "shared"), a, b, strict=True):
        scores += matches(label, c, d, units)
        balances += extremes(label, c, d)
    pairs = []

    def contrast(z, key):
        return z[1]["scores"][key]["current"] - z[0]["scores"][key]["current"]

    for key in a[1]["scores"]:
        x, y = contrast(a, key), contrast(b, key)
        pairs.append(
            dict(
                key=key,
                unit=units[key],
                default_shared_minus_study=x,
                tight_shared_minus_study=y,
                change=y - x,
                ordering_reversed=x * y < 0,
            )
        )
    write(dest / "scores.csv", scores)
    write(dest / "paired.csv", pairs)
    write(dest / "balances.csv", balances)
    write_json(
        dest / "basis.json",
        dict(
            scope="Recompute the same experiments and initial states. No optimization at either tolerance. "
            "Differences in average error retain each metric's scoring unit. Point changes are in observation units. "
            "Compare the ordering of the two current simulations separately from either model's comparison to its original reference. "
            "A near-zero difference can change sign without practical significance.",
            solver="SciPy solve_ivp BDF on the connected cell, atol=rtol × 0.001. Auxiliary preparation calculations can retain their own tolerances.",
            versions=a[0]["versions"],
            signature=a[0]["signature"],
            default_rtol=a[0]["rtol"],
            tight_rtol=b[0]["rtol"],
            fingerprints={
                k: {f: digest(d / f) for f in ("replay.json", "shared/replay.json")}
                for k, d in (("default", default), ("tight", tight))
            },
            comparisons=len(pairs),
            changed_sign=[r["key"] for r in pairs if r["ordering_reversed"]],
            balances="Extremes over reported samples of each assay. Units are embedded in the quantity where applicable. Minima can be slightly negative near depletion. "
            "Reported material residuals are numerical diagnostics, not extra evidence of biological fit.",
        ),
    )
    print(
        len(scores),
        "scores including repeated endpoints,",
        len(pairs),
        "paired,",
        sum(r["ordering_reversed"] for r in pairs),
        "ordering changes",
    )
    for u in sorted(set(r["unit"] for r in scores)):
        r = max((r for r in scores if r["unit"] == u), key=lambda r: abs(r["change"]))
        print(u, r["run"], r["key"], f"{r['change']:.5g}")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("default", type=Path)
    p.add_argument("tight", type=Path)
    p.add_argument("--output", type=Path, default=OUT / "refinement")
    a = p.parse_args()
    compare(a.default, a.tight, a.output)
