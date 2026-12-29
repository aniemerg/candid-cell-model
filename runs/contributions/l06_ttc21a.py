"""Resolve a TTC21A-associated fraction of distal IFT-A cargo.

Supply a distal cohort, TTC21A and active variant 7. Follow cumulative
unloading to l12_cplane.available at varying unloading rates. Include
both loaded states in peripheral cargo and TTC21A balances. Basal TTC21A
remains at the base for this one-way pulse. The shared unresolved motor
routes remain available, so no obligate requirement is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium, motor, tip, retrograde
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_cplane import available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IftAssociation(Component):
    source = (
        "Q8NDW8 rows 857532 and 860909 (IBA). PMID 30929735 Fig S6 "
        "co-immunoprecipitation with IFT components supports association, "
        "without establishing direct binding or stoichiometry. Assume a "
        "single site on a fraction of trains and one explicit unloading "
        "delay. Use variant 7 as a representative motor, its existing "
        "ATP cost and unchanged effective transit coefficient. No motor "
        "preference or intrinsic speed change inferred."
    )
    distal: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    arriving: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    unloading = parameter(1 / T, nonnegative=True)
    load = cycle(
        rate=association * distal * factor,
        per_cycle=[spend(1, factor), move(1, distal, loaded)], publish_extent=True,
    )
    transport = cycle(
        rate=retrograde.activity * active * loaded * atp,
        per_cycle=[move(1, loaded, arriving), move(1, atp, adp)], publish_extent=True,
    )
    unload = cycle(
        rate=unloading * arriving,
        per_cycle=[move(1, arriving, returned), form(1, basal)], publish_extent=True,
    )


factor = cell.stock(cilium, "distal_ttc21a", U)
loaded = cell.stock(cilium, "ttc21a_ift_a", U)
arriving = cell.stock(cytosol, "basal_ttc21a_ift_a", U)
basal = cell.stock(cytosol, "returned_ttc21a", U)
route = IftAssociation(distal=tip, factor=factor, loaded=loaded, active=motor, arriving=arriving,
                       returned=available, basal=basal, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
# Stable optional cohort, synthetic capture and unloading on the 1 T trip scale.
start: dict[Stock, Quantity] = {factor: 0 * U, loaded: 0 * U, arriving: 0 * U, basal: 0 * U}
