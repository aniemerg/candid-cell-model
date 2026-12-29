"""O60896. PMID 15805108, primary human proximal tubule cells
and receptor expression models. NHERF1 interaction with RAMP3
permits AM2 desensitization while opposing internalization.
Resolve the first post-agonist interval, before resensitization.
Compare internal AM2 and NaPi-IIa surface retention at matched
AM2 delivery with varying adrenomedullin. Count one CALCRL and
RAMP3 per additional state, one NHERF1 per held receptor and
one ligand per occupied or internalized receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_am2 import occupied, ligand
from runs.contributions.l08_taut import nherf1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RampRetention(Component):
    source = (
        "Assume NHERF1 capture and desensitization together release "
        "ligand externally. Unprotected uptake retains ligand in "
        "endosomes. Borrow AM2 association and dissociation scales "
        "for scaffold capture and uptake. Hold both products for pulse."
    )
    receptor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    retain = cycle(rate=capture * receptor * scaffold,
                   per_cycle=[move(1, receptor, held), spend(1, scaffold), form(1, hormone)],
                   publish_extent=True)
    internalize = flow(source=receptor, target=internal, rate=uptake * receptor, publish_total=True)


held = cell.stock(cytosol, "desensitized_am2_nherf1_surface", U)
internal = cell.stock(cytosol, "endosomal_occupied_am2", U)
parts: tuple[Component, ...] = (
    RampRetention(receptor=occupied, scaffold=nherf1, held=held, internal=internal, hormone=ligand),
    Access(pool=occupied).named("occupied_am2_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, internal: 0 * U}
