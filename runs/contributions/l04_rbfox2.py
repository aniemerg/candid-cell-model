"""O43251. Cell-based reporter study PMID 16449636 supports
Fox-2-dependent FGFR2 IIIb selection. Represent a responsive nuclear
isoform on the existing optional FGFR2 cohort. Count first commitment
by either regulator. This avoids counting the same precursor twice
without claiming that ESRP1 and RBFOX2 exclude each other physically.
Cooperativity unresolved (PMC2702247). Compare matched ESRP1 and
precursor pulses with and without Fox-2 for cytosolic IIIc and TAP
usage. Include bound in both RNA and factor totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_esrp1 as fgfr
from runs.contributions.l04_srrm1 import Coactivation
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class FoxChoice(Coactivation):
    source = "Match ESRP1 commitment at unit partner and resolution delays of 1 T each."


free = cell.stock(nucleus, "free_rbfox2", U)
bound = cell.stock(nucleus, "rbfox2_fgfr2", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("rbfox2_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear Fox-2 pulse."),
    degradation(free, 0.05 / T, source="Borrow ESRP1 lifetime of 20 T."),
    FoxChoice(free=free, pending=fgfr.precursor, bound=bound, ready=fgfr.iiib,
              capture=1 / (U * T), release=1 / T),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
