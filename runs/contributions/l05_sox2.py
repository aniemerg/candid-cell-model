"""R-HSA-9732125. PMID 22186729 supports Sox2 repression of
Mitf in cranial neural crest development. Transfer the direction
to an optional human precursor cohort. Treat SOX2 occupation as an
alternative silent state at the same effective MITF-M promoter
used by ALX3, LEF1 and PAX3. Physical overlap is not assumed.

Compare SOX10:PAX3 access, MITF-M message and downstream PMEL
at matched promoter totals with varying SOX2. Count one SOX2 and
one promoter equivalent per occupied site. Borrow ALX3 binding and
escape rates without inferring competition at other promoters.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_alx3 as locus
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


free = cell.stock(nucleus, "available_sox2", U)
occupied = cell.stock(nucleus, "mitf_m_sox2_promoter", U)
parts: tuple[Component, ...] = (
    locus.AlxBinding(factor=free, vacant=locus.available, bound=occupied).named("sox2_mitf"),
    Access(pool=free).named("sox2_access"),
    synthesis(free, 0 * U / T, source="Optional SOX2 nuclear supply."),
    degradation(free, 0.1 / T, source="Assume same 10 T free lifetime as SOX10."),
)
start: dict[Stock, Quantity] = {free: 0 * U, occupied: 0 * U}
