"""Optional KAT6A access to the existing K18/K23 H3 cohort.

Q92794 RHEA:45948. PMID 32010779 Fig 1, human complexes on
oligonucleosomes, supports BRPF1-dependent K23 acetylation. Count
active KAT6A:BRPF1:ING5:MEAF6 functional sets, separate from intact
HBO1 complexes. No free KAT6A flux. Assume overlap with the UHRF1
cohort only for the indicated accessible fraction. Mutual exclusion
at K23 follows chemistry. Its effect on DNMT1 depends on the existing
K23-first model and is not an inferred regulatory link.

At fixed tail donor and charged UBE2D1 compare 0 and 0.5 U eligible
complexes. Follow H3K23ub and dual-mark DNMT1 recruitment. Add K23ac
to the four tail states in l09_uhrf1 to recover 0.25 U. No K23ac
removal within the pulse. Each transfer releases one CoA.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_k18 import K18Writing, donor, coa
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_uhrf1 import tail
from runs.nuclear_inventory import cell, nucleus


class Kat6aTransfer(K18Writing):
    source = "PMID 32010779. Borrow K18 dilute 0.3/(U² T) scale for K23. Protons buffered."


active = cell.stock(nucleus, "competent_kat6a_brpf1", U)
k23ac = cell.stock(nucleus, "h3_k18_free_k23ac", U)
start: dict[Stock, Quantity] = {active: 0 * U, k23ac: 0 * U}
writer = Kat6aTransfer(enzyme=active, acceptor=tail, marked=k23ac, donor=donor, coa=coa)
parts: tuple[Component, ...] = (
    writer, RemodelerAccess(pool=tail).named("uhrf1_k23_access"),
    pt.synthesis(active, 0 * U / T, source="Optional assembled KAT6A accessible to this cohort."),
    pt.degradation(active, 0.05 / T, source="Borrow CREBBP 20 T effective lifetime."),
)
