"""c-Cbl monoubiquitinates CIN85 in the receptor complex and commits both.

Reactome R-HSA-182986 (release 99): in the EGF-bound EGFR complex,
CBL monoubiquitinates CIN85 (SH3KBP1, Q96B97). PMID 12218189 (cultured
cells after EGF): Cbl and Cbl-b monoubiquitinate CIN85, the marked
CIN85 is found with polyubiquitinated EGF receptors, and both are
degraded in the lysosome. No rate is reported.

l09_shkbp1 stops at reversible recruitment of CIN85:endophilin to
EGFR-bound c-Cbl and returns all parts intact. Add the two transfers
that follow, each one donor package as l12_spry2 counts them. First
c-Cbl marks CIN85, which closes the return route: the marked complex
is assumed not to fall apart again. Then c-Cbl tags the receptor as
it does without CIN85, which frees c-Cbl, hands ubiquitinated EGFR
to the sorted stock of l12_spry2 that the lysosomal routes consume,
and sends marked CIN85 along with it. Endophilin is assumed to be
released to its free pool at that point.

Release of the unmarked complex is the reuse route and competes
with the mark. Each commitment removes one CIN85 site for good, so
less CIN85 remains for endophilin, SHKBP1 and ATXN2, while c-Cbl and
endophilin come back. The sorted, marked CIN85 is terminal here.
Its digestion follows the receptor and is not resolved. Silent
without the EGF, c-Cbl and CIN85 cohorts.

Compare ubiquitinated EGFR, free CIN85 sites and endophilin for TGN
scission at equal EGFR across CIN85 supplies. Count CIN85 in the
marked complex and sorted stocks, EGFR, c-Cbl and endophilin in the
marked complex. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_ap1_uncoat import sh3gl2
from runs.contributions.l09_shkbp1 import recruited
from runs.contributions.l12_spry2 import active as cbl, donor, sorted_cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cin85Commitment(Component):
    source = (
        "R-HSA-182986, PMID 12218189. Assumed 1/(U T) per transfer at "
        "unit donor, the c-Cbl transfer value of l12_spry2, for the "
        "CIN85 mark and then for the receptor tag. One package per "
        "transfer. Irreversibility of the marked complex and the "
        "release of endophilin are assumptions."
    )
    recruited: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    endophilin: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * recruited * donor,
                 per_cycle=[move(1, recruited, marked), spend(1, donor)], publish_extent=True)
    commit = cycle(rate=transfer * marked * donor,
                   per_cycle=[spend(1, marked), spend(1, donor), form(1, ligase),
                              form(1, receptor), form(1, adaptor), form(1, endophilin)],
                   publish_extent=True)


marked = cell.stock(cytosol, "egfr_cbl_monoub_cin85_sh3gl2", U)
sorted_cin85 = cell.stock(cytosol, "sorted_monoub_cin85", U)
parts: tuple[Component, ...] = (
    Cin85Commitment(recruited=recruited, donor=donor, marked=marked, ligase=cbl,
                    receptor=sorted_cargo, adaptor=sorted_cin85,
                    endophilin=sh3gl2).named("l09_cbl_cin85_commitment"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, sorted_cin85: 0 * U}
