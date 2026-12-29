"""At fixed potassium offset and matched apposed Cx43, compare
junctional transfer and DAB2 capture while varying RIL-mediated SRC
inactivation. Count six local plus six opposing connexins per paired
channel with one local TJP1 site in every new state. Count twelve SRC
units only in assembled. Each closed pair holds twelve phosphates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_tjp1 import mobile
from runs.contributions.l09_annular import plaque
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_met_pxn import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SrcClosure(Component):
    source = (
        "R-HSA-191656 PMID 12907686 and PMID 11124251 cellular "
        "c-Src studies support reduced coupling following Cx43 "
        "tyrosine phosphorylation. Assume junctional access for "
        "the existing competent adhesion SRC cohort. R-HSA-191636 "
        "and PMID 12506110 motivate the ZO-1 complex. Use Reactome's "
        "12 ATP to 12 ADP for full Tyr265 occupancy, assuming a shared "
        "energy budget and coordinated kinase activity on both sides "
        "of this contact. Omit partially marked states. Release SRC "
        "but retain TJP1 upon closure. No reopening or internalization "
        "of the modified fraction during this pulse. Assume 1 T assembly "
        "at unit partners and 2 T residence, sharing above two pools/T. "
        "R-HSA-191654 specifies ZO-1 association before twelve SRC-2 "
        "units bind. Approximate these with the common adhesion pool, "
        "ignoring isoform differences. Divide recruitment by twelve "
        "to count full cohorts at the assumed unit encounter rate. "
        "Assume parallel transfers at the paxillin site rate, "
        "buffering H+. PMID 29449567 TJP1 half-lives 37.437 "
        "and 34.903 h do not set complex lifetime in T."
    )
    src: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(assembled, capacity=limit * assembled, grant=proportional)
    tether_access = share(tethered, capacity=limit * tethered, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    tether = cycle(rate=binding * available * scaffold,
                   per_cycle=[move(1, available, tethered), spend(1, scaffold)])
    leave = cycle(rate=release * tethered,
                  per_cycle=[move(1, tethered, available), form(1, scaffold)])
    recruit = cycle(rate=binding * src * tethered / 12,
                    per_cycle=[move(1, tethered, assembled), spend(12, src)], publish_extent=True)
    abort = cycle(rate=release * assembled,
                  per_cycle=[move(1, assembled, tethered), form(12, src)])
    close = cycle(rate=transfer * assembled * atp,
                  per_cycle=[move(1, assembled, closed), form(12, src), move(12, atp, adp)], publish_extent=True)


tethered = cell.stock(cytosol, "paired_cx43_tjp1", U)
assembled = cell.stock(cytosol, "paired_cx43_tjp1_src", U)
closed = cell.stock(cytosol, "paired_cx43_py265_closed", U)
parts: tuple[Component, ...] = (
    SrcClosure(src=enzyme, available=plaque, scaffold=mobile, tethered=tethered, assembled=assembled,
               closed=closed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {tethered: 0 * U, assembled: 0 * U, closed: 0 * U}
