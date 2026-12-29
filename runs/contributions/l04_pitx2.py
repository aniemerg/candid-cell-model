"""Q99697, PMID 20019746. Mouse C2C12 work links unphosphorylated
Pitx2 and HuR to longer Ccnd1 mRNA lifetime. Assume transfer to a
human myoblast pulse only. Supply mature CCND1 directly for this
scenario without requiring the HHEX-sensitive nuclear route. Represent
a joint complex without assuming direct PITX2-RNA contact. Keep RNA
translatable and protected from shortening until the complex dissociates.

Compare matched CCND1 and HuR with 0 or 1 U available PITX2 for cyclin
synthesis and MYC capture. Count each protected template as one each of
CCND1, HuR and PITX2 and count both ribosome pools. No constitutive
PITX2 or assumption that the different tissue scenarios coincide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_hhex as cyclin, l06_elavl1 as myc, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CyclinProtection(Component):
    source = "Assume concerted capture at 1/T for unit partners and 1 T residence as in MYC binding."
    available: Stock = reads_amount(U)
    hur: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=association * available * hur * message,
                    per_cycle=[move(1, message, occupied), spend(1, available), spend(1, hur)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, message), form(1, available), form(1, hur)])


free = cell.stock(cytosol, "unmodified_pitx2", U)
occupied = cell.stock(cytosol, "pitx2_hur_ccnd1", U)
engaged = cell.stock(cytosol, "pitx2_ccnd1_ribosomes", U)
parts: tuple[Component, ...] = (
    Access(pool=cyclin.message).named("ccnd1_message_access"),
    # PITX2 is drawn by the capture below and by the loss that came
    # with its AP-2:CITED2 source in l07_pitx2_ap2_cited2, so its one
    # sharing policy sits here with the owner of the stock.
    Access(pool=free).named("unmodified_pitx2_access"),
    CyclinProtection(available=free, hur=myc.hur, message=cyclin.message, occupied=occupied),
    tr.Translation(message=occupied, free=tr.free, engaged=engaged,
                   product=cyclin.product).named("protected_ccnd1_translation"),
)
start: dict[Stock, Quantity] = {free: 0 * U, occupied: 0 * U, engaged: 0 * U}
