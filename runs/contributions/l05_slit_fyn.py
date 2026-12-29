"""R-HSA-8981534, PMID 12668668. Resolve FYN docking before
one representative nephrin Tyr1158 transfer for p85 recognition.
The existing l10_nephrin rule owns only the distinct NCK motifs.
Restrict this branch to a short competing engagement window with
one available Tyr1158 per NPHS1 dimer. During this window keep
the six unmarked motifs together. Assume no concurrent NCK
pathway access and no phosphatase recovery. Buffer Mg and H.

Compare NCK recruitment and free FYN for other junctional clients
at equal cluster supply. Both new states count six unmarked motifs
and one KIRREL allotment. Only docked holds a kinase. One ATP
supplies the phosphate retained by each marked dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nephrin import fyn, sites, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FynEncounter(Component):
    source = "Assume IQGAP1 encounter scale and 1 T escape. Borrow FYN unit ATP transfer scale."
    kinase: Stock = reads_amount(U)
    motifs: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * kinase * motifs / 6,
                    per_cycle=[move(1, kinase, docked), spend(6, motifs)], publish_extent=True)
    escape = cycle(rate=off * docked, per_cycle=[move(1, docked, kinase), form(6, motifs)])
    transfer = cycle(rate=activity * docked * atp,
                     per_cycle=[move(1, docked, marked), form(1, kinase), move(1, atp, adp)],
                     publish_extent=True)


docked = cell.stock(cytosol, "nphs1_kirrel_fyn", U)
marked = cell.stock(cytosol, "nphs1_py1158_kirrel", U)
parts: tuple[Component, ...] = (
    FynEncounter(kinase=fyn, motifs=sites, docked=docked, marked=marked, atp=atp_c, adp=adp_c),
    Access(pool=docked).named("slit_fyn_access"),
)
start: dict[Stock, Quantity] = {docked: 0 * U, marked: 0 * U}
