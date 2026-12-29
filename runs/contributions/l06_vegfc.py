"""P49767. At matched ESM1 and matrix VEGF-A165 compare
RAF input and CADM4 capture across mature VEGF-C pulses. Each
occupied unit retains one VEGF-C dimer until escape or release
after a single tracked VEGFR2 phosphate. No pro-VEGF-C or
VEGFR3 assumed in this endothelial cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cadm4 import surface, marked, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatureVegfC(Component):
    source = (
        "PMID 9233800 recombinant mature VEGF-C, VEGFR2 Kd 410 pM. "
        "Assume local 1 nM/U for ligand. Borrow ESM1 branch association "
        "1/(U T), giving 0.41/T escape before phosphorylation. Use "
        "l05_cadm4 preassembled receptor units and assume VEGF-A165 "
        "activation coefficient 2/(U T) with rapid ligand return."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    kd = parameter(0.41 * U, nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=association * receptor * ligand,
                 per_cycle=[move(1, receptor, bound), spend(1, ligand)])
    release = cycle(rate=association * kd * bound,
                    per_cycle=[move(1, bound, receptor), form(1, ligand)])
    prime = cycle(rate=activity * bound * atp,
                  per_cycle=[move(1, bound, marked), form(1, ligand), move(1, atp, adp)],
                  publish_extent=True)


ligand = cell.stock(cytosol, "external_mature_vegfc_dimer", U)
bound = cell.stock(cytosol, "mature_vegfc_vegfr2", U)
parts: tuple[Component, ...] = (
    MatureVegfC(ligand=ligand, receptor=surface, bound=bound, marked=marked, atp=atp_c, adp=adp_c),
    Access(pool=bound).named("mature_vegfc_vegfr2_access"),
)
start: dict[Stock, Quantity] = {ligand: 0 * U, bound: 0 * U}
