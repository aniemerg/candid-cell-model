"""P60903. PMID 12660155 supports association of S100A10
and annexin A2 with TRPV5 and a role in surface expression.
Select the renal epithelial branch. Treat exchangeable intracellular
junctional ANXA2 as accessible near apical carriers, excluding the
extracellular LDLR-facing and muscle pools. Assume delivery returns
the escort, without assigning a direct gating effect.

At equal retained TRPV5 compare calcium entry and PLEKHG4B
recruitment as S100A10 rises. Count two annexin sites and one
S100A10 dimer per assembled or cargo-bound unit. Track channel
tetramers across retained, travelling, surface and CaM-bound states.
No ongoing protein turnover in this trafficking pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_trpv5 import surface
from runs.contributions.l12_plekhg4b import annexin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnnexinDelivery(Component):
    source = (
        "Assume cooperative heterotetramer formation and one escort per "
        "folded channel. Use unit-pool assembly and capture in 1 T, "
        "2 T unoccupied lifetime as for junctional PLEKHG4B. Lump "
        "the last trafficking step into 1 T. No calcium requirement "
        "assigned to S100A10 dimer binding."
    )
    dimer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    travelling: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    build = cycle(rate=association * dimer * partner * partner,
                  per_cycle=[move(1, dimer, assembled), spend(2, partner)], publish_extent=True)
    split = cycle(rate=release * assembled,
                  per_cycle=[move(1, assembled, dimer), form(2, partner)])
    load = cycle(rate=capture * cargo * assembled,
                 per_cycle=[move(1, cargo, travelling), spend(1, assembled)])
    deliver = cycle(rate=transit * travelling,
                    per_cycle=[move(1, travelling, exposed), form(1, assembled)], publish_extent=True)


dimer, tetramer, cargo, loaded = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "apical_s100a10_dimer", "apical_s100a10_anxa2", "retained_trpv5", "s100a10_anxa2_trpv5",
    )
)
parts: tuple[Component, ...] = (
    AnnexinDelivery(dimer=dimer, partner=annexin, assembled=tetramer,
                    cargo=cargo, travelling=loaded, exposed=surface),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
