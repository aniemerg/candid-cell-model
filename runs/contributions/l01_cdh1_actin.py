"""Junctional capture competes with CTNNA1 homodimerization and hence Arp2/3 exclusion.

Reactome R-HSA-9934486. Compare equal surface CDH1:CTNNB1 cohorts
with and without load-dependent stabilization. Count one alpha-catenin in
each of docked, weak and strong, two in the existing homodimer. Contacts
sample filament sides in the dilute limit, leaving all polymer in ACTB.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.contributions.l12_ctnna1 import single
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinContact(Component):
    source = (
        "Buckley et al. PMID 25359979, optical trapping of minimal cadherin "
        "complex on F-actin. Approximate two bond states. Strengthening is "
        "an effective rate at sustained moderate tension, set to zero for "
        "unloaded contacts. Assume release through the weak state. Borrow "
        "CTNNA1 pairing rates for docking and Arp side association for "
        "encounter. Assume weak escape and strengthening each 1/T with "
        "tenfold slower relaxation. No fitted force law."
    )
    sites: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    weak: Stock = reads_amount(U)
    strong: Stock = reads_amount(U)
    docking = parameter(0.3 / (U * T), nonnegative=True)
    release = parameter(0.3 / T, nonnegative=True)
    encounter = parameter(0.7 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    strengthening = parameter(1 / T, nonnegative=True)
    relaxation = parameter(0.1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    alpha_access = share(alpha, capacity=ceiling * alpha, grant=proportional)
    dock_access = share(docked, capacity=ceiling * docked, grant=proportional)
    contact_access = share(weak, capacity=ceiling * weak, grant=proportional)
    recruit = cycle(rate=docking * sites * alpha,
                    per_cycle=[spend(1, sites), spend(1, alpha), form(1, docked)])
    dissociate = cycle(rate=release * docked,
                       per_cycle=[spend(1, docked), form(1, sites), form(1, alpha)])
    attach = flow(source=docked, target=weak, rate=encounter * docked * polymer)
    detach = flow(source=weak, target=docked, rate=escape * weak)
    stabilize = flow(source=weak, target=strong, rate=strengthening * weak, publish_total=True)
    relax = flow(source=strong, target=weak, rate=relaxation * strong)


# p120-positive CDH1:CTNNB1 subset at the cytosolic face. Retain p120 in all states.
sites, docked, weak, strong = (
    cell.stock(cytosol, name, U) for name in (
        "surface_cdh1_ctnnb1", "surface_cdh1_ctnnb1_ctnna1",
        "cdh1_catenins_actin_weak", "cdh1_catenins_actin_strong",
    )
)
contact = CadherinContact(sites=sites, alpha=single, polymer=filament,
                          docked=docked, weak=weak, strong=strong)
parts: tuple[Component, ...] = (contact,)
start: dict[Stock, Quantity] = {sites: 0 * U, docked: 0 * U, weak: 0 * U, strong: 0 * U}
