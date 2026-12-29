"""P56975 GO:0038130 and GO:0030297. PMID 9275162 supports binding
and activation. doi:10.15252/embj.201798858 neuronal work separates
ErbB4 recruitment from kinase-dependent signaling. Track a finite set
of opposing ligand contacts. Occupancy includes unmarked and phosphorylated
receptor. Only the latter reports kinase output, without inferring synapses.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuregulinContact(Component):
    source = (
        "Assume one opposing NRG3 site per receptor signaling unit with "
        "its dimer partner implicit. Choose 1 T encounter at unit inputs, "
        "2 T residence before dissociation and slower 4 T phosphorylation "
        "at 1 U ATP. Each engaged kinase uses one ATP to mark one tail. "
        "Hold marked pairs for this early interval, omitting internalization."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(engaged, capacity=ceiling * engaged, grant=proportional)
    bind = cycle(rate=association * receptor * ligand,
                 per_cycle=[spend(1, receptor), spend(1, ligand), form(1, engaged)])
    release = cycle(rate=dissociation * engaged,
                    per_cycle=[spend(1, engaged), form(1, receptor), form(1, ligand)])
    activate = cycle(rate=activity * engaged * donor,
                     per_cycle=[move(1, engaged, marked), move(1, donor, released)],
                     publish_extent=True)


ligand = cell.stock(cytosol, "opposed_nrg3", U)
receptor = cell.stock(cytosol, "surface_erbb4", U)
engaged = cell.stock(cytosol, "nrg3_erbb4", U)
marked = cell.stock(cytosol, "nrg3_phospho_erbb4", U)
contact = NeuregulinContact(ligand=ligand, receptor=receptor, engaged=engaged, marked=marked,
                             donor=atp_c, released=adp_c)
parts: tuple[Component, ...] = (contact,)
# No ligand by default. At 1 U receptor the marked amount equals its fraction
# numerically. Receptor synthesis and loss neglected in this short pulse.
start: dict[Stock, Quantity] = {ligand: 0 * U, receptor: 1 * U, engaged: 0 * U, marked: 0 * U}
