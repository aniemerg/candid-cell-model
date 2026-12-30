"""Generate a local, offline browser for all original reaction IDs."""

import csv
import json
import re
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path

from runs.hela_gem.genome_source import source

ARMS = ("fed", "withdrawn", "refed")


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def equation(s, rid):
    parts = [[], []]
    j = s.rx[rid]
    for k, value in s.column(rid).items():
        prefix = f"{abs(value):g} " if abs(value) != 1 else ""
        parts[int(value > 0)].append(prefix + s.chemistry[s.met[k]])
    arrow = " ⇌ " if s.lb[j] < 0 and s.ub[j] > 0 else " ← " if s.lb[j] < 0 else " → "
    return arrow.join(" + ".join(group) or "boundary" for group in parts)


def contrasts(directory):
    """Store two signed and two gross rates per active intervention pair."""
    path = directory / "intervention_coverage.json"
    if not path.exists():
        return None
    coverage = json.loads(path.read_text())
    cases = list(coverage["conditions"])
    values = defaultdict(dict)
    for row in rows(directory / "intervention_reactions.csv"):
        j = cases.index(row["case"])
        pair = values[row["reaction_id"]].setdefault(j, [0.0] * 4)
        phase = ("challenge", "recovery").index(row["phase"])
        for i, field in enumerate(("net_fmol_cell_h", "gross_fmol_cell_h")):
            pair[2 * phase + i] = float(f"{float(row[field]):.6g}")
    if len(values) != coverage["union_active"] or cases[0] != "fed":
        raise ValueError("Intervention coverage does not match reaction rates")
    deltas = json.loads((directory / "interventions.json").read_text())["changes"]
    return dict(names=cases, rates=values, changes=[deltas[k] for k in cases])


def make(folder):
    root = folder / "matched"
    s = source()
    facts = json.loads((root / "full_coverage.json").read_text())
    if facts["reactions"] != len(s.ids) or list(facts["by_arm"]) != list(ARMS):
        raise ValueError("Use a complete matched study")
    # Store short series sparsely. An absent interval in an exported
    # complete run means below the 10^-12 pmol storage cutoff.
    timeline = root / "full_windows.csv"
    series = defaultdict(list)
    starts = set()
    if timeline.is_file():
        for r in rows(timeline):
            start = float(r["from_h"])
            starts.add(start)
            series[r["reaction_id"]].append(
                [
                    ARMS.index(r["arm"]),
                    start,
                    float(r["to_h"]),
                    float(f"{float(r['gross_fmol_per_cell_h']):.6g}"),
                    float(f"{float(r['net_fmol_per_cell_h']):.6g}"),
                ]
            )
    jobs = defaultdict(dict)
    for row in rows(root / "full_catalysts.csv"):
        name = row["active_rows"] or "No enzyme assignment"
        label = re.sub(r" \[ENSG\d+\]", "", name).replace("|", " + ")
        evidence = row.get("assay_or_proxy", "")
        if int(row["unknown_stock_terms"]):
            evidence = (evidence + " · " if evidence else "") + "includes assumed abundance"
        jobs[row["reaction_id"]][label] = evidence

    def triple(row, field):
        # The host uses an effective respiratory yield. No individual
        # ATP synthase extent is available. Keep the display blank.
        return [float(f"{float(row[k + field] or 0):.7g}") for k in ARMS]

    reactions = []
    for j, row in enumerate(rows(root / "full_reactions.csv")):
        rid = row["reaction_id"]
        if rid != s.ids[j]:
            raise ValueError("Unexpected release order")
        gene_rule = re.sub(r"ENSG\d+", lambda m: s.symbol[m[0]], s.rules[j])
        net = triple(row, "_net_pmol")
        gross = triple(row, "_gross_pmol")
        allocation = triple(row, "_full_allocation_gross_pmol")
        reactions.append(
            dict(
                id=rid,
                name=row["name"],
                sub=row["subsystem"],
                rule=gene_rule,
                ids=s.rules[j],
                eq=equation(s, rid),
                low=int(s.lb[j]),
                high=int(s.ub[j]),
                role=row["role"],
                host=row.get("host_record", ""),
                why=row.get("use_group", ""),
                forward=row.get("full_forward_support", ""),
                reverse=row.get("full_reverse_support", ""),
                panel=row["kinetic_panel"] == "True",
                open=row["open_direction_before_stocks"] == "True",
                net=net,
                gross=gross,
                allocation=allocation,
                jobs=jobs[rid],
                trace=series[rid],
                chem=row.get("formula_status", ""),
            )
        )
    if len(reactions) != len(s.ids):
        raise ValueError("Incomplete catalogue")
    return dict(facts=facts, rows=reactions, periods=sorted(starts), experiments=contrasts(folder))


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=Path(__file__).parent / "results")
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    out = args.output or args.input / "reactions.html"
    data = json.dumps(make(args.input), ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    template = Path(__file__).with_suffix(".html").read_text()
    out.write_text(template.replace("/*PAYLOAD*/", data.replace("<", r"\u003c")))
    print(out)


if __name__ == "__main__":
    main()
