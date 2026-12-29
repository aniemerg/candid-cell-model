"""R-HSA-9840429 PMIDs 32132706 and 37550454. Follow a finite
cytosolic population of released, preassembled DELE1 C termini.
Count octamers as in the human structural study, with one effective
HRI site per octamer by assumption. HRI units match l01_hri.
Resolve occupancy without assigning a cellular Kd or oligomer ratio.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_hri import hri, spent, phospho, heme, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HriContact(Component):
    source = (
        "Assume a unit encounter and 2 T binding time like the "
        "eIF2B inhibitory contact. Retain heme sensitivity and "
        "test a twofold effective phosphorylation rate while bound "
        "relative to the existing active HRI population. Only free "
        "kinase undergoes the existing turnover."
    )
    fragment: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    k = parameter(2 / (U * U * T), nonnegative=True)
    bind = cycle(rate=on * fragment * kinase,
                 per_cycle=[move(1, fragment, held), spend(1, kinase)])
    leave = cycle(rate=off * held,
                  per_cycle=[move(1, held, fragment), form(1, kinase)])
    transfer = cycle(rate=k * held * substrate * atp * (1 * U) / (signal + 1 * U),
                     per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


fragment = cell.stock(cytosol, "released_dele1_octamer", U)
held = cell.stock(cytosol, "dele1_octamer_hri", U)
parts: tuple[Component, ...] = (
    HriContact(fragment=fragment, kinase=hri, held=held, substrate=spent, product=phospho,
               atp=atp_c, adp=adp_c, signal=heme),
    Access(pool=hri).named("hri_dele1_access"),
    # l03_sifi also draws free octamers. Proportional split at 2/T.
    Access(pool=fragment).named("released_dele1_octamer_access"),
)
# At fixed HRI and heme compare available eIF2B across occupancy.
# Each held unit removes one kinase from the free phosphorylation
# term and retains eight fragments until dissociation.
start: dict[Stock, Quantity] = {fragment: 0 * U, held: 0 * U}
