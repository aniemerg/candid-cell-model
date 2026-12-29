"""GPR88 recruits Gi1 through the Gi2-accessible beta-gamma pool.

Q9GZN0, PMID 35501348 resolves human GPR88–Gi1 complexes. Use a
conditional active orphan receptor input. Neither endogenous ligand
identity nor adrenergic activation follows from the GO label.
At fixed Gi2 and membrane beta-gamma compare ADORA1 exchange across
Gi1 inputs, then vary active GPR88 and compare free GTP for cyclase.

Both trimers retain one Gi1 and a beta-gamma pair. A GDP remains
with free or resting alpha. GTP replaces it on exchange. Hydrolysis
returns one bound GDP and one free phosphate with buffered water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_gnai2 import anchor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GiOneCycle(Component):
    source = (
        "Borrow Gi2 1 T unit assembly and exchange, 4 T GDP complex "
        "residence and 2 T intrinsic reset. Assume rearrangement without "
        "subunit separation until GDP returns."
    )
    alpha: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    intrinsic = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=bind * alpha * anchor, per_cycle=[move(1, alpha, resting), spend(1, anchor)])
    detach = cycle(rate=off * resting, per_cycle=[move(1, resting, alpha), form(1, anchor)])
    activate = cycle(rate=exchange * receptor * resting * donor,
                     per_cycle=[move(1, resting, active), move(1, donor, displaced)], publish_extent=True)
    hydrolyze = cycle(rate=intrinsic * active, per_cycle=[move(1, active, resting), form(1, pi)])


alpha, resting, active, receptor = (cell.stock(cytosol, name, U) for name in (
    "available_gnai1_gdp", "gi1_heterotrimer_gdp", "gi1_heterotrimer_gtp", "active_gpr88",
))
parts: tuple[Component, ...] = (
    Access(pool=anchor).named("membrane_beta_gamma_access"),
    Access(pool=resting).named("gi1_gdp_access"),
    synthesis(receptor, 0 * U / T, source="Optional active GPR88 input."),
    degradation(receptor, 0.1 / T, source="Borrow ADORA1 10 T lifetime."),
    GiOneCycle(alpha=alpha, anchor=anchor, resting=resting, active=active,
               receptor=receptor, donor=gtp, displaced=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, resting, active, receptor)}
