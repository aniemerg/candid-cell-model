"""R-HSA-2327746. Compare free FN washout, TGM2 ammonium production
and alphaVbeta6 site availability with and without alpha5 contacts.
Count a dimer and one talin-bound receptor per occupied contact.
A productive pair yields two immobile sites without a covalent bond.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_tgm2 import free
from runs.contributions.l12_avb6 import vacant
from runs.contributions.l12_krit1 import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibronectinAssembly(Component):
    source = (
        "PMIDs 20690820 and 6643500. Select alpha5beta1 for the "
        "actin-associated beta1 cohort as in l12_fbn1. Assume 1/(U T) "
        "capture and 2 T residence like SNED1. In a traction-permissive "
        "window lump extension, pair retention and receptor release "
        "into one step. Assume 1/(U T) unordered encounters and one "
        "accessible site per retained dimer like l10_tgm2. No force "
        "magnitude or fibril length inferred."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    aggregation = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * receptor * ligand,
                 per_cycle=[move(1, ligand, contact), spend(1, receptor)])
    release_fn = cycle(rate=release * contact,
                       per_cycle=[move(1, contact, ligand), form(1, receptor)])
    deposit = cycle(rate=aggregation * contact * contact / 2,
                    per_cycle=[move(2, contact, sites), form(2, receptor)], publish_extent=True)


occupied = cell.stock(cytosol, "alpha5_beta1_talin_mobile_fn1", U)
route = FibronectinAssembly(receptor=attached, ligand=free, contact=occupied, sites=vacant)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {occupied: 0 * U}
