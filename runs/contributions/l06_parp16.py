"""Compare cytosolic NNMT input and LDH donor availability at fixed
ER-accessible KPNB1. Each modified target retains one ADP-ribose and
releases one nicotinamide. No effect on nuclear import is presumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nnmt import nicotinamide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ERTransfer(Component):
    source = (
        "UniProt Q8N5Y8, PMID 22701565: ER-associated PARP16 modifies "
        "karyopherin-beta1. Count one accessible modification per client "
        "without specifying its residue. Reported NAD Km 290 micromolar "
        "and Vmax 0.7 pmol/h/microgram enzyme at 37 C are assay data, "
        "not established KPNB1 turnover in cells. Assume one U donor at "
        "half saturation and 0.5/T per unit enzyme at saturating donor "
        "in a low-client pulse. No experimental U or T mapping."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * substrate * donor / (donor + 1 * U),
                     per_cycle=[move(1, substrate, modified), spend(1, donor), form(1, released)],
                     publish_extent=True)


active = cell.stock(cytosol, "er_facing_active_parp16", U)
target = cell.stock(cytosol, "er_accessible_kpnb1", U)
modified = cell.stock(cytosol, "mono_adp_ribosylated_kpnb1", U)
reaction = ERTransfer(enzyme=active, substrate=target, modified=modified,
                      donor=nad, released=nicotinamide)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced ER insertion at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume active ER lifetime 20 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, target: 0 * U, modified: 0 * U}
