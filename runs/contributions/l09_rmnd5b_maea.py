"""UPF-Q96G75-Q7L5Y9. RMND5B is the other RING partner of MAEA.

PMID 29911972 (Lampert et al. 2018, read at PMC6037477): the
catalytic core of the human CTLH ligase is MAEA with either RMND5A or
its paralog RMND5B. Mass spectrometry finds the two paralogs in
separate complexes. The reconstituted ligase works with UBE2H and
takes HBP1.

l09_rmnd5a_maea pooled RMND5B out, so RMND5A alone set how much
ligase forms. Here RMND5B competes for the same free MAEA and the
same scaffold and yields the same active ligase. Compare RMND5B
supply with RMND5A supply on and off, then follow active CTLH and its
clients HBP1, HMGCS1, muskelin and LDHA. When RMND5A is plentiful the
two mostly divide MAEA. When it is scarce RMND5B can stand in. Count
MAEA as free, in either pair or in the ligase. RMND5B abundance is
unknown and starts at zero, so the default cell is unchanged.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_gid import ligase
from runs.contributions.l09_rmnd5a_maea import RingAssembly, maea, scaffold
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ParalogAssembly(RingAssembly):
    source = (
        "PMID 29911972 for the exchangeable RING partner, no rate. "
        "Assume the 1/(U T) encounters of l09_rmnd5a_maea and equal "
        "activity of the finished ligase, which was not compared "
        "between paralogs in the text read. The rmnd5a port holds "
        "RMND5B in this instance."
    )


free, pair = states = (
    cell.stock(cytosol, "free_rmnd5b", U), cell.stock(cytosol, "rmnd5b_maea_pair", U),
)
# MAEA and the scaffold keep their policies in l09_rmnd5a_maea.
parts: tuple[Component, ...] = (
    ParalogAssembly(rmnd5a=free, maea=maea, pair=pair, scaffold=scaffold,
                    ligase=ligase).named("l09_rmnd5b_ring_assembly"),
    Access(pool=free).named("l09_free_rmnd5b_access"),
    Access(pool=pair).named("l09_rmnd5b_maea_access"),
    synthesis(free, 0 * U / T, source="Optional RMND5B supply. No Translation makes it."),
    degradation(free, 0.3 / T, source="Borrow the unpaired RMND5A loss of l09_rmnd5a_maea."),
    degradation(pair, 0.1 / T, source="Borrow the RMND5A pair lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
