"""Exercise live SC03 and Boundless stock keys through a batch renewal.

The half-accessible WT cases assign 0.5 of the mature chains to the assembly
pool as an illustrative stress. This fraction is an assumption, independent
of the fit to experimental data. The transcript and loading interruption is
also a model control. All cases start without free queuine in the bath.
"""

from dataclasses import replace
from pathlib import Path

import numpy as np

from runs.hela.cell import Cell, CellConfig, Condition, Q
from runs.hela.context import Context
from runs.hela.profile import load_profile
from runs.hela.salvage import Exposure
from runs.hela.shared import configure
from runs.hela.stock_map import TRANSIT_SUFFIX, immature_qtrt1, q

from ..measures import write
from .simulations import BOTH, DIRECT, DOSE, FOLD, GENES, OFF, SEED, VOLUME


def _sample(trace, i):
    state = trace.states[i]
    row = trace.cell.observe(float(trace.times[i]), state, trace.inputs)
    stocks = {stock.key: float(amount.value) for stock, amount in trace.amounts(i).items()}
    return row, stocks


def _chains(row, stocks, copies_per_u):
    bound = stocks[q.tgt.key] * copies_per_u
    for gene, free_key in zip(GENES, (q.qtrt1.key, q.qtrt2.key), strict=True):
        free = stocks[free_key] * copies_per_u
        immature = stocks.get(immature_qtrt1.key, 0.0) * copies_per_u if gene == "QTRT1" else 0.0
        inaccessible = row[f"inaccessible_{gene.lower()}_u"] * copies_per_u
        total = row[f"{gene}_chains"]
        completed = row[f"{gene}_chains_h"]
        ready = row[f"{gene}_ready_u_h"] * copies_per_u
        yield dict(
            gene=gene,
            total_chains=total,
            immature_chains=immature,
            free_chains=free,
            inaccessible_chains=inaccessible,
            bound_chains=bound,
            chain_residual=immature + free + inaccessible + bound - total,
            completed_chains_h=completed,
            ready_chains_h=ready,
            ready_minus_completed_h=ready - completed,
            mrna_copies=row[f"{gene}_mrna"],
            engaged_ribosomes=row[f"{gene}_ribosomes"],
            nuclear_rna_copies=row.get(f"{gene}_in_flight"),
            mrna_arrivals_h=row[f"{gene}_mrna_synthesis_h"],
            nuclear_recruits_h=row.get(f"{gene}_recruited_h"),
            well_q_pmol=row["medium_q_pmol"],
        )


def _stock_pairs(pre, post, before, after, copies_per_u):
    """Emit exact key names, including blank values for absent optional forms."""
    expected = {
        q.tgt.key: "tgt_u",
        q.qtrt1.key: "free_qtrt1_u",
        q.qtrt2.key: "free_qtrt2_u",
        immature_qtrt1.key: "immature_qtrt1_u",
        q.queuine.key: "q_uM",
    }
    for key, name in expected.items():
        yield dict(
            stock=key,
            before_u=pre.get(key),
            after_u=post.get(key),
            expected_before_u=before[name],
            expected_after_u=after[name],
        )
    copy_keys = {"cytosol.free_ribosomes": "free_ribosomes"}
    for gene in GENES:
        prefix = gene.lower() + "_expression_"
        for name in ("mrna", "ribosomes"):
            copy_keys[f"cytosol.{prefix}{name}"] = f"{gene}_{name}"
        for stage, suffix in TRANSIT_SUFFIX.items():
            copy_keys[f"nucleus.{prefix}{suffix}"] = f"{gene}_{stage}_copies"
    for key, name in copy_keys.items():
        yield dict(
            stock=key,
            before_u=pre.get(key),
            after_u=post.get(key),
            expected_before_u=before[name] / copies_per_u if name in before else None,
            expected_after_u=after[name] / copies_per_u if name in after else None,
        )


def _renewal(blocked, resumed, before, after, pre, post):
    """All packed non-bath coordinates and all mapped intracellular keys."""
    x, y = blocked.states[-1], resumed.states[0]
    indices = np.arange(len(x))
    nonbath = (indices < Q.start) | (indices >= Q.start + 2)
    common = pre.keys() & post.keys()
    cond = resumed.inputs.condition
    dose = DOSE * resumed.cell.well.medium_ml
    packed_changed = np.count_nonzero(x[nonbath] != y[nonbath])
    mapped_changed = sum(pre[key] != post[key] for key in common) + len(pre.keys() ^ post.keys())
    bath = (
        ("glucose_mM", "mM", cond.glucose_mM),
        ("glutamine_mM", "mM", cond.glutamine_mM),
        ("medium_lactate_mM", "mM", cond.lactate_mM),
        ("medium_pyruvate_mM", "mM", cond.pyruvate_mM),
        ("medium_q_pmol", "pmol", before["medium_q_pmol"] + dose),
        ("medium_Q_pmol", "pmol", before["medium_Q_pmol"]),
    )
    for name, unit, target in bath:
        yield dict(quantity=name, unit=unit, before=before[name], after=after[name], target=target)
    for name, count, changed in (
        ("unchanged_nonbath_coordinates", int(nonbath.sum()), packed_changed),
        ("unchanged_mapped_stocks", len(pre.keys() | post.keys()), mapped_changed),
    ):
        yield dict(quantity=name, unit="count", before=count, after=count - changed, target=count)


def mapping(out, rtol=2e-7, refinement=1):
    """Write chain, stock-key and renewal comparisons at the same fixed events."""
    out = Path(out)
    chain_rows, stock_rows, feed_rows = [], [], []
    on = Condition(glucose_mM=5.0, lactate_mM=1.0, pyruvate_mM=0.2)
    off = replace(on, loading=OFF, transcription=OFF)
    for variant in (DIRECT, FOLD, BOTH):
        for suffix, accessible, genotype in (
            ("", 1.0, "WT"),
            ("-half", 0.5, "WT"),
            ("-ko", 1.0, "QTRT1_KO"),
        ):
            label = dict(
                case=variant.name + suffix, accessible_fraction=accessible, genotype=genotype
            )
            boundary = CellConfig(
                well=Exposure(
                    initial_cells=SEED,
                    medium_ml=VOLUME,
                    genotype=genotype,
                    c=Context(accessible_tgt=accessible),
                ),
                start_fractions=load_profile().starts[int(DOSE)],
                finite_glucose=True,
                finite_organic_acids=True,
            )
            cell = Cell(variant(configure(boundary)))
            intact = cell.integrate([0.0, 0.5], on, rtol=rtol)
            blocked = intact.continue_with([0.5, 0.5 + 2.0 / 60.0, 2.0], off, rtol=rtol)
            resumed = blocked.continue_with(
                [2.0, 3.0],
                on,
                renew_carbon=True,
                add_q_nM=DOSE,
                rtol=rtol,
            )
            copies_per_u = cell.context.copies_per_u
            samples = {
                name: _sample(trace, i)
                for name, trace, i in (
                    ("start", intact, 0),
                    ("block", blocked, 0),
                    ("runoff", blocked, 1),
                    ("pre-feed", blocked, -1),
                    ("post-feed", resumed, 0),
                    ("resumed", resumed, -1),
                )
            }
            for phase, (row, stocks) in samples.items():
                chain_rows.extend(
                    dict(**label, phase=phase, time_h=row["time_h"], **values)
                    for values in _chains(row, stocks, copies_per_u)
                )
            before, pre = samples["pre-feed"]
            after, post = samples["post-feed"]
            stock_rows.extend(
                dict(**label, **r) for r in _stock_pairs(pre, post, before, after, copies_per_u)
            )
            feed_rows.extend(
                dict(**label, **r) for r in _renewal(blocked, resumed, before, after, pre, post)
            )
    write(out / "mapping_chains.csv", chain_rows)
    write(out / "mapping_stocks.csv", stock_rows)
    write(out / "mapping_feed.csv", feed_rows)
