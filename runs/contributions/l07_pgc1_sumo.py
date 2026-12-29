"""A deacetylated PGC-1α cohort competes for free NRIP1.

R-HSA-3903017, PMID 19625249. K183 can carry acetyl or SUMO1.
Select K183 as the single tracked acetyl site in the optional
AMPK-primed l10_pgc1a cohort for this comparison. Only its SIRT1
product can enter transfer. Keep both phosphate marks. Assume the
suggested gain in RIP140 interaction applies to this primed fraction.
Use the free corepressor, excluding RORA-associated NRIP1.

Vary NAD at matched AMPK, charged UBC9 and free NRIP1. Follow the
two capture states and competing NRIP1 dual tagging. One PGC-1α and
one NRIP1 per pair. The modified pair retains a single SUMO1 on
PGC-1α. No tag loss or kinase reversal within this short interval.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_nrip1 import bare as nrip1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_znf131 import EnhancedCapture
from runs.contributions.l09_arf import charged, free
from runs.contributions.l10_pgc1a import product
from runs.nuclear_inventory import cell, nucleus


class PgcTag(DNMT1Conjugation):
    source = "PMID 19625249. Borrow 1/(U T) direct UBC9 transfer scale, E3 implicit."


class Rip140Contact(NucleosomeContact):
    source = "Assume basal 1/(U T) association and 2 T mean dwell for the corepressor."


class Rip140Enhanced(EnhancedCapture):
    source = "PMID 19625249. Assume a twofold encounter gain without changing dissociation."


tagged = cell.stock(nucleus, "ppargc1a_2p_k183_sumo1", U)
basal = cell.stock(nucleus, "ppargc1a_2p_rip140", U)
enhanced = cell.stock(nucleus, "ppargc1a_2p_k183_sumo1_rip140", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, basal, enhanced)}
parts: tuple[Component, ...] = (
    PgcTag(loaded=charged, spent=free, reader=product, modified=tagged),
    Rip140Contact(reader=nrip1, free=product, bound=basal),
    Rip140Enhanced(receptor=nrip1, partner=tagged, held=enhanced),
    RemodelerAccess(pool=product).named("pgc1_deacetylated_access"),
)
