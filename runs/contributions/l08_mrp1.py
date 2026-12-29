"""Resolve MAR05442 reduced GSH export for a nonpolarized pulse.

Choose ABCC1 with evidence for free GSH transport. Leave the
reconstruction's ABCC5 assignment unresolved. Compare intracellular
GSH availability and extracellular GGT1 cleavage at equal CTH input.
One ATP yields ADP and phosphate per exported tripeptide equivalent.
Count cysteine through GSH, external Cys-Gly and DPEP1 products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_cth import gsh
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ggt1 import gsh as outside
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutathioneExport(Component):
    source = (
        "PMC4223294 MRP1 review reports apparent GSH Km ~10 mM. "
        "Assume cytosolic 1 mM/U and no competing conjugates. "
        "Borrow MRP4 1/T maximum and 1 U ATP midpoint. Assume "
        "Human-GEM ATP bookkeeping, buffered water and proton."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(10 * U, within=(0.001, 1000))
    pump = cycle(
        rate=turnover * carrier * cyt / (half + cyt) * atp / (1 * U + atp),
        per_cycle=[move(1, cyt, bath), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_abcc1", U)
parts: tuple[Component, ...] = (
    GlutathioneExport(carrier=active, cyt=gsh, bath=outside, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional surface MRP1 pulse."),
    degradation(active, 0.1 / T, source="Assume MRP4 residence of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
