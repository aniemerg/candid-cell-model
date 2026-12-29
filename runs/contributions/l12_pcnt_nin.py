"""PMID 25220058, fibroblast spindle pole localization and anchoring.
Use mitotic PCNT with interphase satellite and appendage inputs off.
Represent a ninein-positive subset requiring PCNT and CEP215 before
ninein recruitment. Leave the centriolin branch unresolved.

At equal CEP215 and polymer compare Kizuna capture and gamma ring
recruitment as ninein varies. Assume these site uses exclude each
other during occupancy. Count one PCNT and CEP215 per complex, one
ninein from recruitment onwards and one terminal polymer equivalent
only when anchored. No whole microtubule or spindle angle inference.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pcnt_cep131 import site
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ccdc120 import nin, polymer
from runs.contributions.l12_lrrk1 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PoleCapture(BAF45Binding):
    source = (
        "Assume one accessible unit per partner and reverse-order "
        "release. Borrow PCNT capture 1/(U T), 2 T residence and "
        "CCDC120 end capture 1/(U T) with assumed 4 T end retention."
    )


pair, loaded, anchored = states = tuple(cell.stock(cytosol, name, U) for name in (
    "pcnt_cep215", "pcnt_cep215_nin", "pcnt_cep215_nin_end",
))
parts: tuple[Component, ...] = (
    PoleCapture(scaffold=site, partner=scaffold, assembled=pair).named("pcnt_cep215_capture"),
    PoleCapture(scaffold=pair, partner=nin, assembled=loaded).named("pcnt_ninein_capture"),
    PoleCapture(scaffold=loaded, partner=polymer, assembled=anchored,
                release=0.25 / T).named("pcnt_astral_anchor"),
    Access(pool=pair).named("pcnt_cep215_access"),
    Access(pool=loaded).named("pcnt_ninein_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
