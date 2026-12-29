"""Q9UIL1. PMID 22354037 human-cell SCOC-FEZ1 and FEZ1-ULK1
interactions. Test relief of inhibition in a ternary complex as
proposed in doi:10.1080/15548627.2015.1100356 FEZ1 entry. Apply
to the accessible autophagy initiation cohort. Free SCOC dimers
also bind ARL1. Count two SCOC chains per ternary complex and one
intact ULK1 unit in each FEZ1-bound state.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ulk import Initiation, kinase, site, primed, atp_c, adp_c
from runs.contributions.l11_scoc import free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FezContact(InhibitorBinding):
    source = (
        "Borrow SCOC-ARL1 1/(U T) association and 0.5/T release for "
        "both encounters. Assume one FEZ1 unit binds ULK1 before a "
        "SCOC dimer joins. Only the ternary restores the original "
        "1/(U² T) Beclin priming activity. UVRAG not included."
    )


fez, held, restored = (
    cell.stock(cytosol, name, U) for name in ("available_fez1", "fez1_ulk1", "scoc_fez1_ulk1")
)
parts: tuple[Component, ...] = (
    FezContact(inhibitor=fez, partner=kinase, bound=held).named("fez1_ulk1_capture"),
    FezContact(inhibitor=free, partner=held, bound=restored).named("scoc_fez1_recruit"),
    Access(pool=held).named("fez1_ulk1_access"),
    Initiation(kinase=restored, site=site, primed=primed, atp=atp_c, adp=adp_c).named("scoc_beclin"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fez, held, restored)}
