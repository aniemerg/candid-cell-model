"""PMID 19592703, human FBP21 WW domains support splicing
activation and SIPP1 association. Test this partnership on an
existing WBP11-dependent TUBGCP6 precursor (PMID 31874114).
Substrate choice and enhanced processing by the pair are assumptions.
Treat the two WW contacts as one multivalent association. Exclude
particle-bound WBP4. At matched WBP11 and precursor vary WBP4 for
retention, GCP6 output and WBP4 available to restrain Brr2.
Count the pair once toward each protein over this closed pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_wbp11 as target, l04_wbp4 as particle
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SippAssistedProcessing(Component):
    source = "Assume twice free WBP11 activity with rapid factor return and buffered splice machinery."
    pair: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    mature = flow(source=precursor, target=template, rate=activity * pair * precursor, publish_total=True)


pair = cell.stock(nucleus, "wbp11_wbp4", U)
parts: tuple[Component, ...] = (
    Access(pool=particle.free).named("free_wbp4_access"),
    # Match WBP4 particle capture at 2/(U T) and 2 T residence.
    CapPartner(cap=particle.free, partner=target.factor, occupied=pair).named("sipp1_fbp21_contact"),
    SippAssistedProcessing(pair=pair, precursor=target.pre, template=target.message),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
