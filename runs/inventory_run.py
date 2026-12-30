"""Measure the installed SC03 scenario in its own illustrative units.

Use the grants held by the engine on each positive-duration interval.
Positive rates establish activity during this run. They alone cannot
show a downstream response to an intervention in a physical HeLa cell.
"""

from collections import Counter, defaultdict
from pathlib import Path
import json
from time import perf_counter

from cellmodel import T, left_edge
from runs import contributions


def exercise(construct, steps, resolve_prc2=False, folder=None):
    start = perf_counter()
    scenario = construct(resolve_prc2=resolve_prc2)
    modules = contributions.installed()
    model = scenario.model
    declarations = {c.name: c for c in model.contributions}
    print(f"{len(modules):,} modules, {len(declarations):,} components, {len(scenario.start):,} initial amounts",
          flush=True)
    issues = scenario.check()
    if issues:
        raise ValueError("\n".join(problem.render() for problem in issues))
    step = 0.01 * T
    result = scenario.solved_by(left_edge(step)).execute(until=steps * step)
    if result.status != "settled":
        raise RuntimeError(result.status + "\n" + "\n".join(f.render() for f in result.findings))
    history = result.history()
    elapsed = perf_counter() - start
    active = set()
    evaluated = set()
    intervals = []
    engine = history.engine
    always_zero = None
    first_positive = {}
    for segment in history.branch.segments:
        if segment.t0 >= segment.t1:
            continue
        positive = {k for k, v in segment.rates.items() if v is not None and v.value > 0}
        for key in positive - active:
            first_positive[key] = float(segment.t0)
        snapshot = engine.snapshot(segment.start, segment.mode)
        zeros = {key for key, value in snapshot.items() if value is not None and value.value == 0}
        if always_zero is None:
            always_zero = zeros
        else:
            always_zero.intersection_update(zeros)
        evaluated.update(k for k, v in segment.rates.items() if v is not None)
        active.update(positive)
        intervals.append(dict(start_T=float(segment.t0), end_T=float(segment.t1), positive_grants=len(positive)))

    def counts(keys):
        return dict(declared=len(keys), evaluated=len(keys & evaluated), positive=len(keys & active))

    # Distinguish a zero request from a positive request constrained by
    # a shared grant. These are observations at the final left edge.
    # A zero read is a candidate explanation, not proof of causality.
    # A rate may read a zero inhibitor or a zero optional branch.
    draws = defaultdict(set)
    for stock, claimants in engine.draw.items():
        if stock in always_zero:
            for key, amount in claimants.items():
                if amount > 0:
                    draws[key].add(stock)
    inactive = {}
    reasons = Counter()
    for key in sorted(engine.governed.keys() - active):
        declared = engine.governed[key]
        request = engine._request(key, snapshot, None)
        reads = set(declared.rate.reads)
        empty = reads & always_zero
        missing = {name for name in reads if name not in snapshot}
        if key not in evaluated or request is None:
            reason = "unresolved"
        elif request.value > 0:
            reason = "positive final request without grant"
        elif request.value < 0:
            reason = "reverse final rate"
        elif draws[key]:
            reason = "zero request with empty reactant"
        elif empty:
            reason = "zero request with zero read"
        else:
            reason = "zero request without persistent empty input"
        inactive[key] = (reason, draws[key], empty, missing)
        reasons[reason] += 1
    rows = []
    for module in modules:
        # Describe a part using the same public operation as compose().
        # Optional substitutions may retire one of a module's donor roles.
        names = [part.describe().name if hasattr(part, "describe") else part.name for part in module.parts]
        parts = [declarations[name] for name in names if name in declarations]
        keys = {rule.key for c in parts for rule in (*c.flows, *c.extents)}
        outcome = ("positive grant" if keys & active else
                   "no positive grant" if keys else
                   "other declarations" if parts else
                   "no default components" if not names else "alternative replaced")
        silent = [inactive[k] for k in sorted(keys - active)]
        examples = set().union(*(drawn or empty for _, drawn, empty, _ in silent))
        rows.append(dict(module=module.__name__, source_parts=len(names), assembled_parts=len(parts),
                         flows_or_cycles=len(keys), positive=len(keys & active), outcome=outcome,
                         first_positive_T=min((first_positive[k] for k in keys & active), default=""),
                         inactive_reasons="|".join(sorted({r[0] for r in silent})),
                         persistent_zero_examples="|".join(sorted(examples)[:4])))
    final = history.branch.values
    changes = {key: (scenario.start[key], final[key]) for key in model.facts() if final[key] != scenario.start[key]}
    report = dict(
        units="Illustrative U and T. No physical time conversion.",
        modules=len(rows), components=len(declarations), outcomes=dict(sorted(Counter(r["outcome"] for r in rows).items())),
        facts=len(model.facts()), starts=len(scenario.start), parameters=len(model.parameters()),
        sharing_rules=len(model.shares()), flows=counts(set(model.flows())), cycles=counts(set(model.extents())),
        inactive_rates=dict(sorted(reasons.items())),
        status=result.status, findings=len(result.findings), resolve_prc2=resolve_prc2, step_T=0.01,
        until_T=float(history.until), intervals=intervals, changed=len(changes),
        minimum_final=min(float(value.value) for value in final.values()),
        elapsed_s=round(elapsed, 3), with_attribution_s=round(perf_counter() - start, 3),
    )
    print(json.dumps(report, indent=2))
    if folder:
        from calibration.hela.measures import write
        dest = Path(folder)
        write(dest/"donor_modules.csv.gz", rows)
        write(dest/"donor_inactive.csv.gz", (
            dict(key=key, final_request_status=reason, always_empty_reactants="|".join(sorted(reactants)),
                 always_zero_reads="|".join(sorted(empty)), unknown_reads="|".join(sorted(missing)))
            for key, (reason, reactants, empty, missing) in inactive.items()
        ))
        write(dest/"donor_changes.csv.gz", (dict(key=k, start=float(a.value), end=float(b.value), unit=str(a.unit))
                                           for k, (a, b) in sorted(changes.items())))
        (dest/"donor_run.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return result
