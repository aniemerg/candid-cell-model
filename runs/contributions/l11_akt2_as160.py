"""With AKT1 fixed compare Rab10 reset and C2CD5 marking during
a finite active AKT2 pulse. Count encounter in AKT2, IRAP and AS160
totals. Completion returns kinase and retains IRAP in the marked
complex. Count six phosphates through the existing AS160 reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_as160 import local, marked
from runs.contributions.l11_c2cd5 import akt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdipocyteEncounter(Component):
    source = (
        "R-HSA-1445144 PMC2678468 adipocyte isoform localization "
        "and AS160 phosphorylation. Assume vesicle-accessible active "
        "AKT2, mutually exclusive with AKT1 and GAP action during "
        "encounter. Use the same six-mark endpoint as l11_as160. "
        "Approximate six sequential transfers by one completion at "
        "1/6 per T at unit ATP with no partial marks retained. "
        "Assume unit encounter, 2 T escape and two pools/T access. "
        "Hepatocyte total TBC1D4 and LNPEP lifetime cannot calibrate "
        "adipocyte encounter abundance or duration."
    )
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    encounter: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter((1 / 6) / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=limit * kinase, grant=proportional)
    choice = share(encounter, capacity=limit * encounter, grant=proportional)
    dock = cycle(rate=binding * kinase * basal,
                 per_cycle=[move(1, basal, encounter), spend(1, kinase)])
    leave = cycle(rate=escape * encounter,
                  per_cycle=[move(1, encounter, basal), form(1, kinase)])
    mark = cycle(rate=activity * encounter * donor,
                 per_cycle=[move(1, encounter, modified), form(1, kinase), move(6, donor, spent)],
                 publish_extent=True)


encounter = cell.stock(cytosol, "active_akt2_as160_irap", U)
parts: tuple[Component, ...] = (
    AdipocyteEncounter(kinase=akt2, basal=local, encounter=encounter,
                       modified=marked, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {encounter: 0 * U}
