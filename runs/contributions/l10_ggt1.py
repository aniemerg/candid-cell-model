"""MAR04175 stoichiometry on the external face of an epithelial
cohort. Separate from intracellular CHAC and LAP3. Compare glutamate
uptake and LAT2 substrate exchange at equal outside GSH. Count one
glutamate, one cysteine and one glycine per tripeptide. Assume a
common bath, neglect polarity and buffer water.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine
from runs.contributions.l08_lat2_gly import cys_o
from runs.contributions.l11_eaat2 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceGlutathioneRecovery(Component):
    source = (
        "P19440 RHEA:28808, human GGT1 GSH Km 10.6 µM per "
        "PMC7949050. Use LAT2 bath 100 µM/U and 1/T turnover. "
        "Assume negligible transpeptidation. P16444 membrane "
        "dipeptidase, EC 3.4.13.19, assume metal-loaded DPEP1 "
        "cleaves free Cys-Gly in 1 T at unit enzyme in dilute limit."
    )
    ggt: Stock = reads_amount(U)
    peptidase: Stock = reads_amount(U)
    tripeptide: Stock = reads_amount(U)
    dipeptide: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    cys: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=turnover * ggt * tripeptide / (0.106 * U + tripeptide),
                  per_cycle=[move(1, tripeptide, dipeptide), form(1, glu)], publish_extent=True)
    second = cycle(rate=cleavage * peptidase * dipeptide,
                   per_cycle=[move(1, dipeptide, cys), form(1, gly)], publish_extent=True)


ggt, dpep, gsh, pair = pools = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_active_ggt1", "surface_active_dpep1", "gsh_outside", "cysteinylglycine_outside",
))
parts: tuple[Component, ...] = (
    SurfaceGlutathioneRecovery(ggt=ggt, peptidase=dpep, tripeptide=gsh, dipeptide=pair,
                               glu=outside, gly=glycine, cys=cys_o),
    *(rule for enzyme in (ggt, dpep) for rule in (
        synthesis(enzyme, 0 * U / T, source="Optional surface cohort without replenishment."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T active residence as for TREH."),
    )),
)
start: dict[Stock, Quantity] = {pool: 0 * U for pool in pools}
