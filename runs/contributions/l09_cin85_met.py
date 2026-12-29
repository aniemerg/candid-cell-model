"""CIN85 with endophilin also lands on ubiquitinated MET, not only on EGFR.

R-HSA-8875482 (Reactome release 99, Negative regulation of MET activity):
CBL recruits CIN85 with endophilin, SH3GL1, SH3GL2 or SH3GL3, to
ubiquitinated MET, citing PMID 11894096 (Petrelli et al. 2002), where the
CBL-CIN85-endophilin complex drives MET internalization.

l09_shkbp1 puts the CIN85:endophilin pair of l07_sh3gl2 on the CBL-EGFR
complex, l09_cbl_cin85 commits that one, and l09_met_eps15_hgs sorts the
ubiquitinated MET of CBL through EPS15:HGS instead. Add the second receptor
for the same adaptor: the pair binds ubiquitinated MET reversibly, and the
complex is internalized into the same luminal MET pool as the EPS15 route.

So the two receptors now compete for one CIN85:endophilin pair, the two
sorting routes compete for the tagged MET, and SHKBP1 of l09_shkbp1 still
blocks the pair for both. The MET and CIN85 cohorts are optional and start
at zero, so the default cell is unchanged.

The adaptor returns when the cargo enters, which keeps it catalytic, unlike
the EGFR route where l09_cbl_cin85 marks and consumes it; whether MET
sorting also marks CIN85 is not reported. No separate dynamin step is
counted here, as the EPS15 route in l09_met_eps15_hgs also lumps entry.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_sh3gl2 import held as pair
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_met_eps15_hgs import late, tagged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MetInternalization(Component):
    source = (
        "R-HSA-8875482 with PMID 11894096 for the complex and the direction. "
        "No rate is reported. Borrow the l09_shkbp1 capture of 1/(U T) and "
        "release of 0.5/T for the CIN85 pair, and the 1/T transit this cell "
        "uses for endosomal entry. One pair per receptor, with the three "
        "endophilins pooled in that unit as l07_sh3gl2 keeps them."
    )
    pair: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * pair * receptor,
                 per_cycle=[move(1, receptor, bound), spend(1, pair)], publish_extent=True)
    let_go = cycle(rate=off * bound, per_cycle=[move(1, bound, receptor), form(1, pair)])
    enter = cycle(rate=transit * bound,
                  per_cycle=[spend(1, bound), form(1, inside), form(1, pair)],
                  publish_extent=True)


bound = cell.stock(cytosol, "cin85_sh3gl2_ub_phospho_met_hgf", U)
# The CIN85:endophilin pair, the ubiquitinated receptor and the luminal pool
# keep their declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    MetInternalization(pair=pair, receptor=tagged, bound=bound,
                       inside=late).named("l09_cin85_met_internalization"),
    Access(pool=bound).named("l09_cin85_met_access"),
)
# Each bound unit counts one MET with its HGF and ubiquitin and one
# CIN85:endophilin pair, which returns when the receptor goes in.
start: dict[Stock, Quantity] = {bound: 0 * U}
