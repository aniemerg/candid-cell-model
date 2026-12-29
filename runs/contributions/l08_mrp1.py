"""Resolve MAR05442 reduced GSH export for a nonpolarized pulse.

MAR06392. doi:10.1152/physrev.00027.2002 reviews MRP1
transport of divalent bile salts. Use taurolithocholate 3-sulfate
in the optional surface cohort. No claim of constitutive hepatic
MRP1 activity. Compare SULT2A1 reverse transfer and GGT1 substrate
under varying conjugate input. Count the sulfate on both sides
and one ATP per exported conjugate. No extra GSH cotransport.

Choose ABCC1 with evidence for free GSH transport. Leave the
reconstruction's ABCC5 assignment unresolved. Compare intracellular
GSH availability and extracellular GGT1 cleavage at equal CTH input.
One ATP yields ADP and phosphate per exported tripeptide equivalent.
Count cysteine through GSH, external Cys-Gly and DPEP1 products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_tlca import sulfate
from runs.contributions.l09_turnover import Access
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
        "Assume cytosolic 1 mM/U and one competing sulfate. "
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
    acid: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    # Assume 1 U sulfate midpoint, tenfold tighter than GSH.
    ks = parameter(1 * U, within=(0.001, 1000))
    _free = turnover * carrier * atp / (1 * U + atp) / (1 + cyt / half + acid / ks)
    transfer = cycle(
        rate=_free * acid / ks,
        per_cycle=[move(1, acid, exported), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    pump = cycle(
        rate=_free * cyt / half,
        per_cycle=[move(1, cyt, bath), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_abcc1", U)
external = cell.stock(cytosol, "outside_taurolithocholate_3_sulfate", U)
parts: tuple[Component, ...] = (
    GlutathioneExport(carrier=active, cyt=gsh, bath=outside, atp=atp_c, adp=adp_c, pi=phosphate_c,
                      acid=sulfate, exported=external),
    Access(pool=sulfate).named("cytosolic_tlca_sulfate_access"),
    synthesis(active, 0 * U / T, source="Optional surface MRP1 pulse."),
    degradation(active, 0.1 / T, source="Assume MRP4 residence of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, external: 0 * U}
