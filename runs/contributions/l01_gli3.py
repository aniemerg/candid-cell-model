"""Connect ciliary STK36 to GLI1 production and disposal.

P10071, PMID 10075717 reports GLI3-mediated activation of the Gli1
promoter and CBP association in Hedgehog signaling. Transfer to a
permissive human activator state. Resolve only the CBP-bound increment.
Compare nascent GLI1 supply and l12_gli1 proteasome loading across
STK36 pulses at matched AMPK. Add occupied to GLI3, CBP and promoter
balances. All six GLI1 states including peptides count toward output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gli1 import client
from runs.contributions.l12_stk36 import complexed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GliPromoter(Component):
    source = (
        "Borrow l12_stk36 nuclear encounter and residence scales. "
        "Assume one coactivated unit per promoter, with dissociation "
        "from DNA before CBP release. Ignore GLI3 repressor processing."
    )
    activator: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=bind * activator * site,
                    per_cycle=[move(1, site, occupied), spend(1, activator)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, site), form(1, activator)])


class GliMessage(MNTTemplate):
    source = (
        "Borrow the MNT 0.01 U background Pol II weight for occupied "
        "sites, rapid processing and export. Assume translated GLI1 "
        "enters the cytosolic AMPK-accessible fraction immediately."
    )


site = cell.stock(nucleus, "gli1_promoter", U)
occupied = cell.stock(nucleus, "gli1_promoter_gli3_crebbp", U)
message, inactive, engaged = (cell.stock(cytosol, name, U) for name in
                              ("gli1_mrna", "inactive_gli1_mrna", "gli1_ribosomes"))
parts: tuple[Component, ...] = (
    Access(pool=complexed).named("gli3_crebbp_access"),
    GliPromoter(activator=complexed, site=site, occupied=occupied),
    GliMessage(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("gli1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=client).named("translate_gli1"),
)
start: dict[Stock, Quantity] = {
    site: 0.01 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}
