"""PMID 23644468: CEP162 recognizes axonemal microtubules and
supports transition-zone protein assembly with CEP290. Compare
TULP3 entry and NPHP5 occupancy across CEP162 input with TCTN1
supplied before recruitment. Count one CEP290 opportunity and
one distal CEP162 per encounter. Trace TCTN1 through positioned,
TMEM67-bound and TMEM216-bound forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_tectonic import tectonic
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_nphp5 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxonemeRecognition(SkaPairing):
    source = (
        "Use prepositioned axoneme-competent CEP162. Assume a local "
        "CEP290 unit unavailable to NPHP5 during the encounter. "
        "Borrow Tectonic association 1/(U T) and 2 T residence."
    )


class TectonicArrival(Component):
    source = (
        "Assume a reusable recruitment opportunity for TCTN1 at "
        "1/(U T), stable positioning after handoff and no direct "
        "TCTN1 interaction required. No CEP290 delivery by CEP162."
    )
    encounter: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=mobile, target=local,
                   rate=recruitment * encounter * mobile, publish_total=True)


distal, held, mobile = (cell.stock(cytosol, name, U) for name in (
    "distal_cep162", "distal_cep162_cep290", "tctn1_before_zone_recruitment",
))
parts: tuple[Component, ...] = (
    AxonemeRecognition(first=distal, second=sites, pair=held),
    TectonicArrival(encounter=held, mobile=mobile, local=tectonic),
)
start: dict[Stock, Quantity] = {distal: 0 * U, held: 0 * U, mobile: 0 * U}
