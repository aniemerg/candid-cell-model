"""At matched Golgi Rab2A-GTP and mitotic phase vary active ERK2.
Compare GRASP55 bridges and COPI-accessible cargo. Both contacts
hold one GTP-Rab2A, BLZF1 and GRASP55. Only the second retains a
phosphate. Supply Golgi Rab separately from autophagosomal Rab2A.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_blzf1 import seed, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_grasp55_mark import MitoticScaffoldMark, active, pair, marked, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabGolgin(Component):
    source = (
        "R-HSA-2422927 PMID 11739401 medial Golgi complex. Assume "
        "one GTP-Rab2A on the BLZF1-GRASP55 seed at BLZF1 unit "
        "association and 1 T residence. Preserve the complex through "
        "marking then release a non-bridging scaffold. Assume no "
        "nucleotide reset during the pulse. Hepatocyte BLZF1 and "
        "GORASP2 totals 6280 and 169000 copies/cell (PMID 35579278 "
        "rows 8973/9131) suggest testing limiting golgin, no U mapping."
    )
    seed: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    golgin: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=binding * seed * rab, per_cycle=[move(1, seed, bound), spend(1, rab)])
    leave = cycle(rate=escape * bound, per_cycle=[move(1, bound, seed), form(1, rab)])
    release = cycle(rate=escape * modified,
                    per_cycle=[move(1, modified, phospho), form(1, golgin), form(1, rab)])


class BoundMark(MitoticScaffoldMark):
    source = (
        "PMIDs 11408587 and 18385516. Select MAPK1 and one effective "
        "T225 mark from the annotated T222/T225 region given mitotic "
        "mass spectrometry evidence for T225. Assume free and bound "
        "scaffolds share the same 1/T unit transfer and phase gate."
    )


rab, bound, modified = states = tuple(cell.stock(cytosol, name, U) for name in (
    "golgi_rab2a_gtp", "rab2a_gtp_golgin45_grasp55", "rab2a_gtp_golgin45_grasp55_pt225",
))
parts: tuple[Component, ...] = (
    RabGolgin(seed=seed, rab=rab, bound=bound, modified=modified, golgin=free, phospho=marked),
    Access(pool=bound).named("rab2a_golgin45_access"),
    BoundMark(kinase=active, phase=pair, plain=bound, marked=modified, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
