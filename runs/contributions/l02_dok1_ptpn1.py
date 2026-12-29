"""PMID 14766979 links PTP1B to p62Dok phosphorylation and Ras
signaling in fibroblasts. Model direct dephosphorylation as a
candidate mechanism, without the separate RASA1 expression change.
Use one effective phosphotyrosine on mobile DOK1 with access to
the cytosolic ER face. Select a RASA1 recruitment-competent cohort.
Bound DOK1 is protected and remains localized until GAP escape.
Only released unmarked DOK1 joins the existing integrin comparison.

Vary PTP1B at fixed marked input and monitor NRAS reset, beta3
occupancy and talin. Return one Pi per DOK1 reset and one per GTP
hydrolysis. Each occupied NRAS retains GTP, DOK1-P and RASA1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_dok1 import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ptpn1 import active as ptp
from runs.contributions.l12_rasa1 import RasEncounter, active, nras, gdp, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DokReset(Component):
    source = "Assume unit PTP1B encounter as for INSR and buffered water. Ignore inhibited phosphatase."
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * enzyme * marked,
                  per_cycle=[move(1, marked, plain), form(1, pi)], publish_extent=True)


marked, pair, occupied = states = tuple(cell.stock(cytosol, name, U) for name in (
    "phospho_dok1", "phospho_dok1_rasa1", "phospho_dok1_rasa1_nras_gtp",
))
parts: tuple[Component, ...] = (
    DokReset(enzyme=ptp, marked=marked, plain=free, pi=phosphate_c),
    Access(pool=marked).named("phospho_dok1_access"),
    # Borrow DOK2 unit association and 2 T escape, retaining RASA1 chemistry.
    SkaPairing(first=marked, second=active, pair=pair).named("dok1_rasa1_capture"),
    RasEncounter(enzyme=pair, loaded=nras, occupied=occupied, spent=gdp, pi=phosphate_c).named("dok1_ras_reset"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
