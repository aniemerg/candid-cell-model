"""Compare active PDSS with inactive PDSS at 1 U FPP and 16 U IPP.

Follow l12_ggps1.extension and dolichol precursor supply. The reaction
includes net delivery from the existing cytosolic pools to matrix enzyme,
without specifying a carrier or assuming unconstrained membrane diffusion.
C15 plus seven C5 units supplies a C50 tail. The ring and downstream
ubiquinone chemistry are outside this accounting step.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import fpp, ipp
from runs.contributions.l03_rars2 import ppi
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DecaprenylSynthesis(Component):
    source = (
        "Q5T2R2 rows 471456 (IDA) and 471472 (matrix TAS). PMID 16262699 "
        "and human UniProt Q86YH6 support an active PDSS1-PDSS2 "
        "heterotetramer. Resolve only the Q10 branch. Pool sequential "
        "trans additions and transport into a single low-occupancy "
        "step with 0.5/T initial FPP use at 16 U IPP and 1 U enzyme. "
        "The 7:1 debit represents composition, not kinetic order."
    )
    active: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.03125 / (U * U * T), nonnegative=True)
    condense = cycle(
        rate=activity * active * primer * unit,
        per_cycle=[spend(1, primer), spend(7, unit), form(1, tail), form(7, released)],
        publish_extent=True,
    )


active = cell.stock(matrix, "assembled_pdss1_pdss2", U)
tail = cell.stock(matrix, "all_trans_decaprenyl_diphosphate", U)
route = DecaprenylSynthesis(active=active, primer=fpp, unit=ipp, tail=tail, released=ppi)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced import and tetramer assembly.")
loss = degradation(active, 0.05 / T, source="Assume 20 T active lifetime like matrix PDK4.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, tail: 0 * U}
