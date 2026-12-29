"""P03971. PMID 34801555 ELISA and receptor binding model found
~1000-fold weaker prodomain association after bivalent capture.
PMID 34155118 supports two AMHR2 per ligand dimer. Treat prodomain
release as immediate on second engagement during a dilute pulse.
The encounter reserves an entire local receptor pair although only
one chain binds initially. No cleavage of intact precursor here.

Swap a mature AMH pulse for equimolar cleaved complex and compare
onset of ALK2 and ALK3 marking. Count ligand in complex, encounter,
mature and bound, receptor pairs in free, encounter and bound,
and prodomain dimers in complex, encounter and released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_amhr2 import free, bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AmhCapture(Component):
    source = (
        "Borrow mature AMH capture and escape scales for the first contact. "
        "Assume local second contact takes 1 T. Neglect rebinding of "
        "displaced prodomain in this pulse. Reuse mature pair dissociation."
    )
    ligand: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    encounter: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    close = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * ligand * pair,
                 per_cycle=[spend(1, ligand), move(1, pair, encounter)])
    dissociate = cycle(rate=escape * encounter,
                       per_cycle=[form(1, ligand), move(1, encounter, pair)])
    displace = cycle(rate=close * encounter,
                     per_cycle=[move(1, encounter, occupied), form(1, released)], publish_extent=True)


complexed = cell.stock(cytosol, "external_cleaved_amh_prodomain_complex", U)
first = cell.stock(cytosol, "monovalent_amh_amhr2_pair", U)
released = cell.stock(cytosol, "external_amh_prodomain_dimer", U)
parts: tuple[Component, ...] = (
    AmhCapture(ligand=complexed, pair=free, encounter=first, occupied=bound, released=released),
    Access(pool=free).named("amhr2_pair_access"),
    Access(pool=first).named("amh_first_contact_fates"),
)
start: dict[Stock, Quantity] = {complexed: 0 * U, first: 0 * U, released: 0 * U}
