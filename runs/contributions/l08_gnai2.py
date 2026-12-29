"""Membrane Gi2 recruitment and receptor-catalyzed exchange.

P04899 row 123243 (EXP, GTPase) and 123328 (IDA, cytoplasmic face of
plasma membrane). PII S0021925818545671 reports bovine cortex A1 receptor
coupling to Gi2 among multiple partners. Assume an active receptor pulse
and pooled membrane beta-gamma. No specific human pairing fraction inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GiCycle(Component):
    source = (
        "PMID 14673086, intact-cell FRET supports Gi rearrangement. Keep "
        "beta-gamma occupied through activation and intrinsic hydrolysis. "
        "Assume reversible docking only in GDP state, prelipidated subunits "
        "and no protein retirement over the short redistribution pulse."
    )
    alpha: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    # Assume unit-input assembly and exchange on 1 T scales, slower
    # heterotrimer release. Bound nucleotide stays with alpha at undocking.
    dock = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    intrinsic = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=dock * alpha * anchor,
                    per_cycle=[spend(1, alpha), spend(1, anchor), form(1, resting)])
    detach = cycle(rate=release * resting,
                   per_cycle=[spend(1, resting), form(1, alpha), form(1, anchor)])
    activate = cycle(rate=exchange * receptor * resting * donor,
                     per_cycle=[move(1, resting, active), move(1, donor, displaced)],
                     publish_extent=True)
    # Only bound GTP hydrolyzes here. Do not release a second free GDP.
    hydrolyze = flow(source=active, target=resting, rate=intrinsic * active, publish_total=True)


alpha = cell.stock(cytosol, "available_gnai2_gdp", U)
anchor = cell.stock(cytosol, "membrane_g_beta_gamma", U)
resting = cell.stock(cytosol, "gi2_heterotrimer_gdp", U)
active = cell.stock(cytosol, "gi2_heterotrimer_gtp", U)
receptor = cell.stock(cytosol, "active_adora1", U)
signal = GiCycle(alpha=alpha, anchor=anchor, resting=resting, active=active,
                 receptor=receptor, donor=gtp, displaced=gdp)
supply = synthesis(receptor, 0 * U / T, source="Isolated active receptor pulse without replacement.")
loss = degradation(receptor, 0.1 / T, source="Assume 10 T effective active lifetime.")
parts: tuple[Component, ...] = (
    signal, supply, loss,
    # The active receptor is drawn by loss here and by adenosine release in
    # l06_adora1. Its one policy sits here with its owner.
    Access(pool=receptor).named("active_adora1_access"),
)
# Add unit alpha, anchor and receptor with a shared GTP pulse. Both
# membrane states count toward both partner totals. Cyclase sees free GTP.
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, anchor, resting, active, receptor)}
