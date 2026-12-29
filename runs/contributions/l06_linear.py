"""For a linear MAP1B pulse disable lumped initiation in l05_cap and
l05_eif4a. Vary eIF4B/H allotments. Each scanning complex holds one
licensed message, one ribosome equivalent and one initiator factor set.
Committed ribosomes finish on the existing l05_cap translation route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_cap as cap
from runs.contributions.l05_eif4a import active
from runs.contributions.l05_exchange import ready, spent
from runs.contributions.translation import free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LinearInitiation(Component):
    source = (
        "Reactome 99 R-HSA-157849: eIF4G-eIF3 contact recruits 43S to "
        "eIF4F/B/H-loaded linear message. Use MAP1B as illustrative capped "
        "template without asserting its conformation. Pool 43S assembly "
        "with recruitment, reserve matching 60S, buffer eIF3, eIF1A and "
        "initiator tRNA. Read helicase during scanning. "
        "Count matched B/H allotments over a closed pulse. Assume one "
        "start/T at unit inputs and 3/T cap access. Reactome 99 "
        "R-HSA-72621: assume eIF4A assistance without assigning a "
        "mechanical role. Charge one ATP per scan as a lower-bound "
        "scenario, 1 T at unit ATP and helicase. Retain factors in "
        "48S for another 1 T before commitment. eIF2 "
        "nucleotide exchange follows l05_exchange."
    )
    template: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    initiator: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    access_rate = parameter(3 / T, nonnegative=True)
    cap_access = share(template, capacity=access_rate * template, grant=proportional)
    recruitment = parameter(1 / (U * U * U * T), nonnegative=True)
    commitment = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=recruitment * template * ribosome * accessory * initiator,
                    per_cycle=[move(1, ribosome, occupied), spend(1, template),
                               spend(1, accessory), spend(1, initiator)])
    scanning_rate = parameter(1 / (U * U * T), nonnegative=True)
    scan = cycle(rate=scanning_rate * occupied * helicase * atp,
                 per_cycle=[move(1, occupied, recognized), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)
    start_chain = cycle(rate=commitment * recognized,
                        per_cycle=[move(1, recognized, engaged), form(1, template),
                                   form(1, accessory), form(1, discharged)], publish_extent=True)


accessory = cell.stock(cytosol, "eif4b_eif4h_allotments", U)
scanning = cell.stock(cytosol, "map1b_linear_scanning", U)
recognized = cell.stock(cytosol, "map1b_linear_48s", U)
initiation = LinearInitiation(template=cap.licensed, ribosome=free, accessory=accessory,
                              helicase=active, initiator=ready, discharged=spent,
                              occupied=scanning, engaged=cap.engaged, recognized=recognized,
                              atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (initiation,)
start: dict[Stock, Quantity] = {accessory: 0 * U, scanning: 0 * U, recognized: 0 * U}
