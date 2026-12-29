"""Optional SRC-1 coactivator activity on the finite H3 tail pool.

Q15788 RHEA:45948, PMID 9296499 Fig 3, in vitro H3/H4 tail activity
and PCAF association. Assign K14 as a representative H3 acceptor
shared with PCAF. Specific site preference is unknown. No inference
that SRC-1 duplicates PCAF or requires PCAF to catalyze transfer.

Reserve a distinct fraction of ligand-competent ESR1 for SRC-1
recruitment outside the named TFF1 locus (PMID 7481822, ligand-
dependent receptor coactivation). Assume one available NCOA1 per
dimer, rapid access to permissive chromatin and activity confined
to that complex. Compare equal ESR1 and acetyl donor at 0 or 0.5 U
NCOA1. Each complex withholds one receptor from TFF1 while K14
acetylation competes with existing SAGA writes and supplies the K14ac
cohort. Count one CoA per modified tail.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_esr1 import esr1
from runs.contributions.l05_pcaf989 import h3, h3ac
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_k18 import K18Writing
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import acetyl_coa, coa
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class SRC1Recruitment(BAF45Binding):
    source = "Q15788. Borrow ZNF131 baseline 1/(U T) encounter and 2 T residence."


class SRC1Transfer(K18Writing):
    source = "PMID 9296499. Borrow CREBBP 0.3/(U² T) scale pending residue-specific activity."


free = cell.stock(nucleus, "free_ncoa1", U)
bound = cell.stock(nucleus, "esr1_ncoa1", U)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional receptor-positive input."),
    degradation(free, 0.05 / T, source="Assume 20 T mean free lifetime as for p300."),
    RemodelerAccess(pool=free).named("ncoa1_access"),
    SRC1Recruitment(scaffold=esr1, partner=free, assembled=bound),
    SRC1Transfer(enzyme=bound, acceptor=h3, marked=h3ac, donor=acetyl_coa, coa=coa),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
