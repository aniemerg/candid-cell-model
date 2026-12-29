"""Q9UP95 RHEA:72427, 1 K+ with 1 Cl-. PMID 10913127 compared KCCs
in Xenopus oocytes, with apparent KCC1 K+ Km 25.5 mM (UniProt).
Water and osmole units here have no molar calibration. Assume a
reference amount of 1 U per 1 U water for each ion. Track the
transport-competent surface cohort in a permissive osmotic state.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.contributions.l12_aqp8 import inside, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceKCC1(Component):
    source = (
        "Ideal activities. Cross-multiply water volumes to preserve "
        "the sign of the K-Cl concentration product difference. "
        "A shared saturating denominator bounds total throughput, "
        "assuming a 1 U^4 reference scale. Match the l05_gabaa "
        "KCC2 dilute coefficient at unit volumes. No voltage term."
    )
    active: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    wi: Stock = reads_amount(U)
    wo: Stock = reads_amount(U)
    turnover = parameter(0.2 / T, nonnegative=True)
    _out = ki * ci * wo * wo
    _in = ko * co * wi * wi
    _scale = turnover * active / (1 * U * U * U * U + _out + _in)
    export = cycle(rate=_scale * _out, per_cycle=[move(1, ki, ko), move(1, ci, co)])
    uptake = cycle(rate=_scale * _in, per_cycle=[move(1, ko, ki), move(1, co, ci)])


active = cell.stock(cytosol, "surface_active_kcc1", U)
parts: tuple[Component, ...] = (
    SurfaceKCC1(active=active, ki=potassium_in, ko=potassium_out,
                ci=chloride_in, co=chloride_out, wi=inside, wo=outside),
    # SPAK marking in l09_kcc1_spak draws on the same cohort as the loss here.
    Access(pool=active).named("l09_surface_active_kcc1_access"),
    synthesis(active, 0 * U / T, source="Closed permissive pulse as in KCC2."),
    degradation(active, 0.05 / T, source="Borrow KCC2 20 T surface lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
