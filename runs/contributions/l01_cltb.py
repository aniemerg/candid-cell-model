"""Supply mitotic TACC3 and kinetochore sites with an AP1B cargo pulse.

Track mobile lattice + AP1B loaded cargo + CLTB bridges. Add each bridge
to the shared CKAP5 and engaged KNL1 counts alongside CLTA bridges. The
preassembled CLTA scaffold in l01_bridge remains a distinct cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_knl import attached
from runs.contributions.l01_bridge import ckap5
from runs.contributions.l08_ap1b import lattice
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ClathrinRedistribution(Component):
    source = (
        "CPX-26711 Description, unresolved (0) counts. PMC3049211 mitotic "
        "fiber bridging, PMC3181507 TACC3-dependent localization. Assume "
        "one exchangeable CLTB-CLTC coat equivalent, one TACC3 and one "
        "CKAP5 per engagement, without isoform-specific preference. "
        "Treat available Golgi capacity as mobilizable before commitment. "
        "Competition in a transition window is a hypothesis, not an "
        "explanation of global mitotic trafficking changes (PMC3939358). "
        "Borrow 1 T binding at unit pools and 2 T residence from CLTA. "
        "Allow two unit demands per T for shared mobile partners."
    )
    coat: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    capacity = parameter(2 / T, nonnegative=True)
    coat_access = share(coat, capacity=capacity * coat, grant=proportional)
    partner_access = share(partner, capacity=capacity * partner, grant=proportional)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(
        rate=association * coat * partner * scaffold * site,
        per_cycle=[spend(1, coat), spend(1, partner), spend(1, scaffold), spend(1, site), form(1, linked)],
    )
    return_coat = cycle(
        rate=release * linked,
        per_cycle=[spend(1, linked), form(1, coat), form(1, partner), form(1, scaffold), form(1, site)],
    )


tacc3 = cell.stock(cytosol, "available_mitotic_tacc3", U)
linked = cell.stock(cytosol, "kmn_cpx26711_bridged", U)
partition = ClathrinRedistribution(coat=lattice, partner=ckap5, scaffold=tacc3,
                                  site=attached, linked=linked)
parts: tuple[Component, ...] = (partition,)
start: dict[Stock, Quantity] = {tacc3: 0 * U, linked: 0 * U}
