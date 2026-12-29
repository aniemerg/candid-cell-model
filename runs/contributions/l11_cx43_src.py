"""At fixed potassium offset and matched apposed Cx43, compare
junctional transfer and DAB2 capture while varying RIL-mediated SRC
inactivation. Count six local plus six opposing connexins per assembled
or closed channel, with one local TJP1 site in both and one SRC unit
only while assembled. Each closed pair holds twelve phosphates.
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
        "Borrow paxillin site rate, dividing by twelve for serial "
        "transfer. Buffer H+. PMID 29449567 TJP1 half-lives 37.437 "
        "and 34.903 h do not set complex lifetime in T."
    )
    src: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(assembled, capacity=limit * assembled, grant=proportional)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * src * available * scaffold,
                    per_cycle=[move(1, available, assembled), spend(1, src), spend(1, scaffold)])
    abort = cycle(rate=release * assembled,
                  per_cycle=[move(1, assembled, available), form(1, src), form(1, scaffold)])
    close = cycle(rate=transfer * assembled * atp / 12,
                  per_cycle=[move(1, assembled, closed), form(1, src), move(12, atp, adp)], publish_extent=True)


assembled = cell.stock(cytosol, "paired_cx43_tjp1_src", U)
closed = cell.stock(cytosol, "paired_cx43_py265_closed", U)
parts: tuple[Component, ...] = (
    SrcClosure(src=enzyme, available=plaque, scaffold=mobile, assembled=assembled,
               closed=closed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {assembled: 0 * U, closed: 0 * U}
