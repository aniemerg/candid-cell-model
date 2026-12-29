"""OmniPath Q09013 to O14974. PMID 11287000 reports direct
MYPT1 phosphorylation by DMPK and reduced phosphatase activity.
T654 denotes the study substrate. Count one inhibitory phosphate
without imposing its numbering on human splice forms. Use the
existing SR-associated DMPK in a muscle pulse with nearby MYPT1:PP1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dmpk import active as dmpk
from runs.contributions.l02_mypt1 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PhosphataseInhibition(Component):
    source = (
        "Assume dilute access to the cytoplasmic face of the SR. Borrow "
        "l01_dmpk encounter hazard at unit ATP and kinase but transfer one "
        "phosphate per targeting subunit. Use l12_rock2 joint access and "
        "4 T mean reset with implicit phosphatase. Test complete inhibition "
        "with both partners retained and no additional marks while held."
    )
    kinase: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(0.05 / (U * U * T), nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    block = cycle(rate=transfer * kinase * available * atp,
                  per_cycle=[move(1, available, inhibited), move(1, atp, adp)], publish_extent=True)
    recover = cycle(rate=recovery * inhibited,
                    per_cycle=[move(1, inhibited, available), form(1, pi)])


inhibited = cell.stock(cytosol, "dmpk_modified_mypt1_pp1", U)
reaction = PhosphataseInhibition(kinase=dmpk, available=active, inhibited=inhibited,
                                 atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (reaction,)
# Count inhibited in both PP1 and MYPT1 totals, separate from ROCK2 product.
start: dict[Stock, Quantity] = {inhibited: 0 * U}
