"""Trace realized work to the full release, including every zero-flux column."""

import re
from functools import lru_cache

import numpy as np

from .files import write_csv, write_json
from .genome_input import BUFFER, CARBON, DIGEST, LOADS
from .genome_source import source
from .host_flux import KineticRecords
from .network import CHARGING, PC, TASKS, J
from .support import inactive
from .units import AA

THRESHOLD = 1.0e-6  # pmol/well, about 602,000 reaction events in the well


@lru_cache(maxsize=1)
def release_chemistry():
    """Test the source's explicit formulas without inventing acyl groups.

    A steady-state row can be perfectly closed when the upstream reaction
    itself has a generic group or imbalanced formula. Report separately.
    """
    s = source()
    counts = []
    for raw in s.formulas:
        if not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", raw):
            counts.append({})
            continue
        c = {}
        for key, n in re.findall(r"([A-Z][a-z]?)(\d*)", raw):
            c[key] = c.get(key, 0) + int(n or 1)
        counts.append({} if c.keys() & {"X", "R"} else c)
    names = sorted({key for c in counts for key in c})
    elem = np.array([[c.get(key, 0.0) for c in counts] for key in names])
    atoms = elem @ s.original
    charge = s.charges @ s.original
    unknown = np.array([not c for c in counts], dtype=float) @ abs(s.original)
    tags = []
    for j in range(len(s.ids)):
        if s.systems[j] == "Exchange/demand reactions":
            label = "exchange"
        elif unknown[j]:
            label = "generic or incomplete"
        elif np.max(abs(atoms[:, j])) > 1.0e-8 or abs(charge[j]) > 1.0e-8:
            label = "release formula residual"
        else:
            label = "balanced explicit formula"
        tags.append(label)
    return np.asarray(tags)


def full_balance(g, arm, net, last, paths):
    """Reconstruct *all* internal balances from integrated quantities."""
    s = g.s
    native = s.original @ net
    # Consume positive net AA supply. Add the carbon, high energy
    # phosphates and reduced cofactors actually paid by the host.
    bridge = (
        g.port
        @ np.r_[
            [-paths[J["whole_aa_" + k]] for k in AA],
            np.zeros(len(AA)),
            [paths[J["whole_" + k]] for k in (*CARBON, "ATP", "ATP_m", "NADPH", "NADH")],
            paths[J["whole_lysosome_H"]],
        ]
    )
    product = np.zeros(len(s.mids))
    for k, v in last.products.items():
        product[s.met[k]] = v
    residual = native + bridge - product
    rows = [
        dict(
            arm=arm,
            metabolite=s.mids[i],
            name=s.chemistry[i],
            native_formation_pmol=native[i],
            host_to_network_pmol=bridge[i],
            incorporated_pmol=product[i],
            residual_pmol=residual[i],
        )
        for i in np.flatnonzero(abs(native) + abs(bridge) + abs(product) > 1.0e-10)
    ]
    exterior = {}
    for j, k in g.exchanges.items():
        if k not in BUFFER:
            key = "FA" if k == "linoleate" else k
            exterior[key] = exterior.get(key, 0.0) - net[j]
    gaps = {}
    for k, v in exterior.items():
        paid = paths[J["whole_O2" if k == "O2" else "whole_bath_" + k]]
        if k == "FA":
            paid += paths[J["whole_bath_linoleate"]]
        gaps[k] = paid - v
    return rows, dict(
        max_abs_inventory_error_pmol=float(np.max(abs(residual))),
        max_abs_exchange_error_pmol=float(max(abs(z) for z in gaps.values())),
        protein_error_pmol=float(paths[J["whole_proteome"]] - paths[CHARGING].sum()),
        membrane_error_pmol=float(paths[J["whole_membranes"]] - paths[PC]),
        births=float(1000 * paths[J["whole_coenzymes"]]),
        glycan_transfer_pmol=last.products.get("MAM00140r", 0.0),
    )


def add_genome_window(row, quota):
    if quota is None:
        return
    for i, key in enumerate(LOADS):
        row[key + "_isolated_fraction"] = quota.feasible[i]
        row[key + "_max_abs_Sv"] = quota.residual[i]
        row[key + "_selected_reactions"] = np.count_nonzero(quota.gross[:, i] > 1.0e-12)


def interval_fluxes(adapter, kinetic, segment):
    """Return actual integrated extents, including passive host records."""
    from runs.hela.cell import POS

    ends = [*segment.windows[1:], segment.end]
    for a, b in zip(segment.windows, ends, strict=True):
        change = b.state - a.state
        hours = change[POS["cell_hours"]] * adapter.cell.well.initial_cells
        delta = change[adapter.y.paths]
        whole = a.inputs.resources.plan.genome
        net = whole.net @ delta[TASKS]
        additional = whole.gross @ delta[TASKS]
        gross = additional.copy()
        kinetic.add(change, delta, net, gross)
        yield a.time_h, b.time_h, hours, net, gross, additional


def periods(adapter, arms):
    """Break totals down by accepted interval, even at a feed.

    Use exact live cell-hours from the host rather than a trapezoidal
    count estimate or the population at the end of an interval.
    """
    kinetic = KineticRecords(adapter)
    g = adapter.solver.genome
    for arm, parts in arms.items():
        for segment in parts:
            for a, b, hours, net, gross, _ in interval_fluxes(adapter, kinetic, segment):
                for j in np.flatnonzero(gross > 1.0e-12):
                    yield dict(
                        arm=arm,
                        from_h=a,
                        to_h=b,
                        live_cell_hours=hours,
                        reaction_id=g.s.ids[j],
                        net_pmol=net[j],
                        gross_pmol=gross[j],
                        net_fmol_per_cell_h=1000 * net[j] / hours,
                        gross_fmol_per_cell_h=1000 * gross[j] / hours,
                    )


def whole_report(out, adapter, arms):
    g = adapter.solver.genome
    if g is None:
        return
    s, e = g.s, g.sites
    kinetic = KineticRecords(adapter)
    tracked = kinetic.tracked
    admitted = np.asarray(e.gross @ (g.bound > 0.0)).ravel() > 0.0
    counts = {}
    union = np.zeros(len(s.ids), dtype=bool)
    ledgers = {}
    catalysts = []
    balances = []
    bath = []
    products = set()
    actual = []
    chemistry = release_chemistry()
    for name, parts in arms.items():
        last = parts[-1].end
        totals = np.zeros((g.ncol, len(LOADS)))
        for k, x in last.history.items():
            totals[k] = x
        directional = totals.sum(axis=1)
        for j in np.flatnonzero(directional > 1.0e-12):
            choice = e.choices[j]
            sub = choice.genes
            catalysts.append(
                dict(
                    arm=name,
                    reaction_id=s.ids[choice.reaction],
                    direction=choice.sign,
                    rule_at_source=s.rules[choice.reaction],
                    selected_complex=" & ".join(s.symbol[k] for k in sub),
                    source_genes="|".join(sub),
                    ecmodel_terms=choice.borrowed,
                    assay_or_proxy=" | ".join(choice.assays),
                    unknown_stock_terms=sum(k not in s.measurements for k in sub),
                    active_rows="|".join(
                        (adapter.enzymes.names + e.names)[k] for k in e.cost[:, j].nonzero()[0]
                    ),
                    **{k + "_pmol": v for k, v in zip(LOADS, totals[j], strict=True)},
                    gross_pmol=directional[j],
                )
            )
        paths = last.state[adapter.y.paths]
        net = e.incidence @ directional
        products.update(last.products)
        actual.append(net.copy())
        gross = e.gross @ directional
        contribution = gross.copy()
        balance, checks = full_balance(g, name, net, last, paths)
        balances.extend(balance)
        kinetic.add(last.state, paths, net, gross)
        audit = list(kinetic.exchanges_by_pool(name, last.state, paths, net))
        bath.extend(audit)
        checks["max_abs_well_exchange_error_pmol"] = max(abs(r["residual_pmol"]) for r in audit)
        if np.max(np.abs(net) - gross) > 1.0e-6:
            raise ArithmeticError("Absolute net extent exceeds gross throughput")
        ledgers[name] = (net, gross, contribution)
        on = gross > THRESHOLD
        union |= on
        counts[name] = dict(
            active=int(on.sum()),
            cumulative_checks=checks,
            active_by_formula_status={
                k: int(np.count_nonzero(on & (chemistry == k))) for k in sorted(set(chemistry))
            },
            active_outside_kinetic_panel=int((on & ~tracked).sum()),
            active_host_records=int(on[list(kinetic.labels)].sum()),
            active_in_whole_allocation=int(np.count_nonzero(contribution > THRESHOLD)),
            active_subsystems=len({s.systems[k] for k in np.flatnonzero(on)}),
            by_task={
                task: int(np.count_nonzero((e.gross @ totals[:, i]) > THRESHOLD))
                for i, task in enumerate(LOADS)
            },
        )

    groups, forward, reverse, support = inactive(g, products, tracked, union, actual)

    def catalogue():
        for j, rid in enumerate(s.ids):
            if s.systems[j] == "Artificial reactions":
                role = "no artificial objective"
            elif j in kinetic.labels:
                role = "host record"
            elif rid == "MAR06916":
                role = "host effective yield only"
            elif g.assigned[j]:
                role = "host assigned"
            elif g.unpaired[j] and g.closed[j]:
                role = "unpaired source charge"
            elif j in g.exchanges:
                role = "medium " + g.exchanges[j]
            elif g.closed[j]:
                role = "outside medium"
            else:
                role = "metabolic network"
            row = dict(
                reaction_id=rid,
                name=s.names[j],
                subsystem=s.systems[j],
                gene_rule=s.rules[j],
                lower_mmol_gDW_h=s.lb[j],
                upper_mmol_gDW_h=s.ub[j],
                role=role,
                formula_status=chemistry[j],
                charge_residual=(
                    g.charge_gap[j] if s.systems[j] != "Exchange/demand reactions" else None
                ),
                kinetic_panel=bool(tracked[j]),
                host_record=kinetic.labels.get(j, ""),
                open_direction_before_stocks=bool(admitted[j]),
                use_group=groups[j],
                full_forward_support=forward[j],
                full_reverse_support=reverse[j],
            )
            for name, (net, gross, extra) in ledgers.items():
                row[name + "_net_pmol"] = net[j] if rid != "MAR06916" else None
                row[name + "_gross_pmol"] = gross[j] if rid != "MAR06916" else None
                row[name + "_full_allocation_gross_pmol"] = extra[j]
            yield row

    write_csv(out / "full_reactions.csv", catalogue())
    write_csv(out / "full_catalysts.csv", catalysts)
    write_csv(out / "full_balance.csv", balances)
    write_csv(out / "full_exchanges.csv", bath)
    write_csv(out / "full_windows.csv", periods(adapter, arms))
    write_json(
        out / "full_coverage.json",
        dict(
            source_sha256=DIGEST,
            metabolites=len(s.mids),
            reactions=len(s.ids),
            nonzero_stoichiometry=s.original.nnz,
            genes=len(s.genes),
            mapped_stock=len(s.measurements),
            with_gene_rules=sum(bool(k) for k in s.rules),
            exchange_reactions=len(s.exchanges),
            internal_release_charge_residuals=int(g.unpaired.sum()),
            kinetic_panel=int(tracked.sum()),
            kinetic_path_reactions=len(kinetic.panel),
            host_records=len(kinetic.labels),
            directional_activities=g.ncol,
            host_interface_columns=g.port.shape[1],
            open_direction_before_stocks=int(admitted.sum()),
            open_or_kinetic_before_stocks=int(np.count_nonzero(admitted | tracked)),
            threshold_gross_pmol=THRESHOLD,
            by_arm=counts,
            support=support,
            union_active=int(union.sum()),
            union_active_outside_kinetic_panel=int((union & ~tracked).sum()),
            interpretation="Open denotes a permitted direction in the full allocation before medium, enzyme and mass constraints. The kinetic panel includes direct path reactions and host records. Active means cumulative gross throughput above threshold, counted once per release reaction including history before restart. Host respiratory ATP yield does not resolve individual ATP synthase turnovers.",
        ),
    )
