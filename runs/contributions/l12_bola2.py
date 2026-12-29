"""Maturation of translated cytosolic CIAPIN1 by a finite cluster donor.

R03 CPX-6861 row 940, Complex properties and participant list. Count
preassembled donors of one GLRX3 and two BOLA2 with two [2Fe-2S] clusters.
PMID 26613676: purified human proteins support transfer of both clusters
to one apo-anamorsin. PMID 27519415: human cell evidence for CIAPIN1
loading. Track cluster equivalents and proteins, omitting ligand chemistry.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnamorsinMaturation(Component):
    source = (
        "PMID 26613676. Pool sequential or concerted transfers into one "
        "completion. Leave the intact unloaded donor available for future "
        "recharging. Conserve both proteins during the short loading pulse. "
        "At 1 U of donor the effective maturation rate matches the common "
        "1/T translation completion rate by assumption."
    )
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=encounter * donor * apo,
        per_cycle=[spend(1, donor), spend(1, apo), form(1, discharged), form(1, holo)],
        publish_extent=True,
    )


message = cell.stock(cytosol, "ciapin1_message", U)
inactive = cell.stock(cytosol, "ciapin1_inactive_message", U)
engaged = cell.stock(cytosol, "ciapin1_ribosomes", U)
apo = cell.stock(cytosol, "ciapin1_apo", U)
holo = cell.stock(cytosol, "ciapin1_holo", U)
donor = cell.stock(cytosol, "cpx6861_two_clusters", U)
discharged = cell.stock(cytosol, "cpx6861_empty", U)
supply = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=apo,
).named("translate_ciapin1")
decay = tr.MessageDecay(message=message, inactive=inactive).named("ciapin1_decay")
loading = AnamorsinMaturation(donor=donor, discharged=discharged, apo=apo, holo=holo)
# l03_cia_coupling also spends loaded donor, to fuse its two clusters.
parts: tuple[Component, ...] = (supply, decay, loading, Access(pool=donor).named("cpx6861_donor_access"))
# A pulse of message competes for shared ribosomes when supplied. The
# assumed 0.5 U of donor carries 1 U of cluster equivalents in total.
start: dict[Stock, Quantity] = {
    message: 0 * U, inactive: 0 * U, engaged: 0 * U, apo: 0 * U, holo: 0 * U,
    donor: 0.5 * U, discharged: 0 * U,
}
