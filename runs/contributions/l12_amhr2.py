"""Finite AMH receptor occupancy in an ALK3-limited scenario.

Q16671 GO:1990272. Borrow dimeric ligand and paired AMHR2 sites from
the ectodomain structure PMID 34155118. PMID 15897891 finds ALK3
mediating AMH responses in SMAT-1 cells with ALK2 able to compensate.
Assume this alternative is available in a compatible human context.
No downstream tissue outcome or general ALK2 preference is inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l03_acvr2a as bmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HormoneActivation(Component):
    source = (
        "Count one binding unit per pair of surface AMHR2 chains. "
        "Assume 1 T capture at unit ligand, 2 T residence and one "
        "effective ALK2 activation at a time. Borrow ACVR2A kinetics "
        "and one ATP per ALK2. Both receptor cohorts compete for the "
        "same inactive pool, allowing both unit reference rates. Only "
        "the existing ALK2 component phosphorylates SMAD1."
    )
    ligand: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(partner, capacity=ceiling * partner, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * ligand * free,
                 per_cycle=[spend(1, ligand), spend(1, free), form(1, bound)])
    release = cycle(rate=dissociation * bound,
                    per_cycle=[spend(1, bound), form(1, ligand), form(1, free)])
    transfer = cycle(rate=activation * bound * partner * atp,
                     per_cycle=[spend(1, partner), spend(1, atp), form(1, active), form(1, adp)],
                     publish_extent=True)


# Cytosol indexes the surface boundary as in l03_acvr2a. Compare equal
# ligand pulses across ALK2 inputs. Free + bound and ligand + bound are fixed.
ligand = cell.stock(cytosol, "external_amh_dimer", U)
free = cell.stock(cytosol, "surface_amhr2_pairs", U)
bound = cell.stock(cytosol, "surface_amh_amhr2", U)
route = HormoneActivation(ligand=ligand, free=free, bound=bound, partner=bmp.alk2,
                          active=bmp.activated, atp=bmp.atp_c, adp=bmp.adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {ligand: 0 * U, free: 1 * U, bound: 0 * U}
