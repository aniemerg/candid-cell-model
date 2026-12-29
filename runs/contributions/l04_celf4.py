"""doi:10.1038/s41467-023-41730-8. Developing cortex study
reports synaptophysin derepression in mouse. Borrow direction for
a supplied human neuronal SYP message. Assume one effective CELF4
binding unit masks new initiation without blocking elongation.
Keep shortening unchanged on either form to isolate translation.
Use the Golgi cargo equivalent defined by l11_rab33a. Assume
one chain per tracked cargo and pool membrane insertion and ER
exit before handoff. At fixed template compare KIF1A allocation
and delivered synaptophysin across CELF4 inputs. Count free and
bound reader together, and one chain through all cargo states.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l04_ybx3 import ProtectedSlc
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab33a import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SypTransit(Component):
    source = "Assume 1 T effective sorting delay, matching unit-input Rab33A capture."
    chain: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    deliver = flow(source=chain, target=golgi, rate=turnover * chain)


free, message, held, inactive, busy, chain = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "neuronal_celf4", "syp_message", "celf4_syp", "syp_inactive", "syp_ribosomes", "syp_before_golgi",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=message).named("syp_message_access"),
    # l01_celf4_tnnt2 draws the same reader to the cTNT enhancer.
    Access(pool=free).named("neuronal_celf4_access"),
    Access(pool=held).named("syp_bound_access"),
    # Reuse 2/(U T) and 0.5/T masking exchange from MAP1B.
    CapPartner(cap=message, partner=free, occupied=held).named("celf4_syp_binding"),
    ProtectedSlc(held=held, reader=free, inactive=inactive, loss=0.25 / T).named("syp_bound_loss"),
    tr.MessageDecay(message=message, inactive=inactive).named("syp_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("syp_translation"),
    SypTransit(chain=chain, golgi=cargo),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
