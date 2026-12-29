"""Mitotic centrosome pulse. Compare gamma-ring recruitment at equal
PLK1 and variable gravin. Count PLK1 in free and tethered forms,
gravin in all three forms, and CDK5RAP2 across free, dispersed,
LRRK1-marked and ring-associated forms. Marks persist in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_lrrk1 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GravinCapture(Component):
    source = (
        "PMID 23063527, CDK1-cyclin B1 phosphorylation of AKAP12 "
        "Thr766 recruits PLK1. PMID 29282278, cultured mitotic cells, "
        "mobile PLK1 associated with CEP215 Ser613 phosphorylation and "
        "defocusing. Assume 1:1 capture, only mobile PLK1 accesses free "
        "CEP215 and dispersed material is unavailable for local "
        "LRRK1 recruitment. Borrow IRP2 and LRRK1 unit transfer rates, "
        "assume 1 T capture at unit scaffold and 2 T residence."
    )
    cdk: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    dispersed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    availability = share(free, capacity=limit * free, grant=proportional)
    allocation = share(local, capacity=limit * local, grant=proportional)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=priming * cdk * anchor * atp,
                  per_cycle=[move(1, anchor, marked), move(1, atp, adp)])
    bind = cycle(rate=binding * marked * free, per_cycle=[move(1, free, tethered), spend(1, marked)])
    detach = cycle(rate=release * tethered, per_cycle=[move(1, tethered, free), form(1, marked)])
    disperse = cycle(rate=transfer * free * local * atp,
                     per_cycle=[move(1, local, dispersed), move(1, atp, adp)], publish_extent=True)


anchor, marked, free, tethered, dispersed = (
    cell.stock(cytosol, name, U) for name in (
        "mitotic_gravin", "gravin_pt766", "mobile_active_plk1", "gravin_pt766_plk1", "dispersed_cdk5rap2_ps613",
    )
)
parts: tuple[Component, ...] = (
    GravinCapture(cdk=pair, anchor=anchor, marked=marked, free=free, tethered=tethered,
                  local=scaffold, dispersed=dispersed, atp=atp_c, adp=adp_c),
    synthesis(free, 0 * U / T, source="Optional activated PLK1 supply."),
    degradation(free, 0.1 / T, source="Borrow LRRK1 lifetime, protect tethered kinase."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (anchor, marked, free, tethered, dispersed)}
