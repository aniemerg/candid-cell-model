"""Compare matched dADP pulses with and without dTTP from DTYMK/NDPK.
Phosphate exchange shifts both DCTD and RRM1 feedback without using ATP
directly. Each direction preserves dADP+dATP, dTDP+dTTP and dATP+dTTP.
Pit recruitment by l12_nme1 withdraws mobile enzyme from this reaction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dtdp, dttp
from runs.contributions.l02_glycan import kinase
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c


class DeoxynucleotideExchange(Component):
    source = (
        "Human-GEM MAR06614, human NDP kinase A phosphohistidine "
        "mechanism Biochem J 403 (2007) 149. Lump the two half reactions "
        "with buffered Mg, no trapped phosphate and common 1 U occupancy "
        "scales. Assume unit equilibrium ratio, no base preference and "
        "1/T exchange scale for the mobile NDPK cohort, borrowing the "
        "unit-input scale of pit recharge. No isoform fractions inferred."
    )
    mobile: Stock = reads_amount(U)
    ad: Stock = reads_amount(U)
    at: Stock = reads_amount(U)
    td: Stock = reads_amount(U)
    tt: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * mobile / (1 * U + ad + at + td + tt) / (1 * U)
    to_adenine = cycle(
        rate=_rate * ad * tt,
        per_cycle=[move(1, ad, at), move(1, tt, td)], publish_extent=True,
    )
    to_thymine = cycle(
        rate=_rate * at * td,
        per_cycle=[move(1, at, ad), move(1, td, tt)], publish_extent=True,
    )


exchange = DeoxynucleotideExchange(mobile=kinase, ad=dadp, at=datp, td=dtdp, tt=dttp)


class NdpKinaseReturn(Component):
    source = (
        "Human-GEM MAR04044 RHEA:27677 and MAR04635 RHEA:27685. Same NDPK "
        "pool and transient histidyl phosphate assumption as above. "
        "Match l02_rrm1 and l01_dctd forward coefficient to close the dATP/dTTP/ATP "
        "exchange triangle at unit equilibrium ratios. Buffered Mg. "
        "More ADP can drain dATP inhibition of RRM1, retaining both "
        "adenylate families separately. Likewise dTTP donation "
        "competes with ASMTL and relieves DCTD inhibition."
    )
    mobile: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(
        rate=efficiency * mobile * donor * acceptor,
        per_cycle=[move(1, donor, spent), move(1, acceptor, product)], publish_extent=True,
    )


adenine_return = NdpKinaseReturn(
    mobile=kinase, donor=datp, spent=dadp, acceptor=adp_c, product=atp_c,
).named("ndpk_datp_return")
thymine_return = NdpKinaseReturn(
    mobile=kinase, donor=dttp, spent=dtdp, acceptor=adp_c, product=atp_c,
).named("ndpk_dttp_return")
parts: tuple[Component, ...] = (
    exchange, adenine_return, thymine_return, Access(pool=datp).named("cytosolic_datp_access"),
)
start: dict[Stock, Quantity] = {}
