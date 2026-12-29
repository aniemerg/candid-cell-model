"""Q96P16. RPRD1A-dependent HDAC2 access at the CCND1 promoter.

PMID 25697359 supports p15RS recruitment of HDAC2 to TCF4 sites
and lower H3 acetylation. Use the buffered TCF convention of l07_fos_sumo
at the shared TAF1 site, without selecting a lysine. doi:10.1038/nsmb.2853
supports RPRD1A and RPRD1B homo- and heterodimers. Assume only the AA
pair supports repression here and mixed dimers lack either locus activity
in this limiting case. No CTD phosphatase chemistry is inferred.

At fixed TAF1 and RPRD1B vary RPRD1A and compare nuclear cyclin D1
RNA export and HDAC2 left for NuRD assembly. Count one promoter and
acetyl group in the engaged complex until cleavage. Each turnover
returns the intact reader-enzyme complex and releases one acetate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_hdac2 import free
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rprd1b import RprdPair, chain as b
from runs.contributions.l09_taf1 import marked, plain
from runs.nuclear_inventory import cell, nucleus


class P15Contact(BAF45Binding):
    source = "Assume 1/(U T) and 0.5/T exchange matching RPRD1B and CCND1 contacts."


class CyclinErasure(Component):
    source = "Assume one cleavage/T per saturated HDAC2 matching the TFF1 dwell scale. Water buffered."
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    remove = cycle(rate=turnover * bound,
                   per_cycle=[spend(1, bound), form(1, enzyme), form(1, unmarked), form(1, acetate)],
                   publish_extent=True)


a, aa, ab, enzyme, bound, acetate = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_rprd1a", "rprd1a_homodimer", "rprd1a_rprd1b", "rprd1a_hdac2",
    "ccnd1_tcf_rprd1a_hdac2", "ccnd1_hdac2_acetate",
))
parts: tuple[Component, ...] = (
    RprdPair(chain=a, pair=aa).named("rprd1a_pair"),
    P15Contact(scaffold=a, partner=b, assembled=ab).named("rprd_mixed"),
    P15Contact(scaffold=aa, partner=free, assembled=enzyme).named("rprd1a_hdac2_capture"),
    P15Contact(scaffold=marked, partner=enzyme, assembled=bound).named("ccnd1_rprd1a"),
    CyclinErasure(bound=bound, enzyme=enzyme, unmarked=plain, acetate=acetate).named("rprd1a_cyclinerasure"),
    *(RemodelerAccess(pool=s).named(f"rprd1a_access_{i}") for i, s in enumerate((a, b, aa, enzyme, bound))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
