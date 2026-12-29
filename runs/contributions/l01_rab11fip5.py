"""Polarized epithelial pulse. Compare CEP164-dependent Rabin8
delivery at matched targeting RAB11A-GTP as apical cargo varies.

One moving carrier holds one receptor-bound polymeric IgA unit,
one phosphorylated effector unit and one GTP-loaded Rab11A. Return
both proteins intact. Stop at apical arrival before receptor cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l10_dusp7 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalSorting(Component):
    source = (
        "Q9BXF6 PMID 20717956 MDCK transcytosis and ERK phosphorylation "
        "of Rab11-FIP5. Assume ERK2 transfers one effective phosphate "
        "per adaptor unit and resolve only the marked increment. Borrow "
        "unit-input 1 T marking and carrier loading. Assume 2 T transit "
        "with motor and fusion machinery permissive. Omit Rab hydrolysis "
        "during effector cycling and ignore editing over this short pulse."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    rab11: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    apical: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * free * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)])
    sort = cycle(rate=loading * marked * rab11 * cargo,
                 per_cycle=[move(1, cargo, carrier), spend(1, marked), spend(1, rab11)])
    deliver = cycle(rate=transit * carrier,
                    per_cycle=[move(1, carrier, apical), form(1, marked), form(1, rab11)],
                    publish_extent=True)


free, marked, cargo, carrier, apical = states = tuple(cell.stock(cytosol, key, U) for key in
    ("free_rab11fip5", "erk_p_fip5", "endosomal_pigr_piga", "pigr_piga_fip5_rab11a", "apical_pigr_piga"))
parts: tuple[Component, ...] = (
    ApicalSorting(kinase=active, free=free, marked=marked, rab11=rab, cargo=cargo,
                  carrier=carrier, apical=apical, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
