"""STK38 reader capture redirects SUV39H1 to the shared K9me2 substrate.

Q15208 GO:0140566 IDA 432773. PMID 32537488, cellular chromatin
recruitment and binding assays, supports recognition of H4K31-UFM1
and recruitment of SUV39H1 independent of STK38 kinase activity.
No STK38 phosphorylation reaction is inferred. Use an already modified
tail pulse (e.g. 0.5 U within the four H4 equivalents). The cytosolic
ribosome UFM1 cohort remains separate. The reader and its mark are
conserved whether or not the methyltransferase is engaged.

Assume one functional unit of each partner. Supply H3K9me2 by moving
a subset of free K9 into the shared me2 pool. Use the same methyl-transfer
scale as SETDB2. Only free SUV39H1 undergoes turnover. Exclude protein
already assigned to the eNoSC scaffold from this extra recruitment pool.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_kmt2a as donor, l07_setdb2 as k9
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class STK38Contact(NucleosomeContact):
    source = "PMID 32537488. Assume the common 1/(U T) encounter and 2 T residence."


class LocalTrimethylation(k9.FinalMethyl):
    source = "PMID 32537488. Treat local H3K9me2 as the immediate acceptor."


mark = cell.stock(nucleus, "h4k31_ufm1", U)
reader = cell.stock(nucleus, "free_stk38", U)
occupied = cell.stock(nucleus, "stk38_h4k31_ufm1", U)
suv39h1 = cell.stock(nucleus, "available_suv39h1", U)
active = cell.stock(nucleus, "stk38_bound_suv39h1", U)
start: dict[Stock, Quantity] = {
    mark: 0 * U, reader: 0.5 * U, occupied: 0 * U, suv39h1: 0.5 * U, active: 0 * U,
}
bind = STK38Contact(reader=reader, free=mark, bound=occupied).named("stk38_contact")
recruit = STK38Contact(reader=suv39h1, free=occupied, bound=active).named("suv39h1_contact")
writer = LocalTrimethylation(
    enzyme=active, substrate=k9.me2, product=k9.me3, sam=donor.sam, sah=donor.sah,
)
parts: tuple[Component, ...] = (
    synthesis(suv39h1, 0.025 * U / T, source="Assume replacement at 0.5 U free."),
    degradation(suv39h1, 0.05 / T, source="Match SETDB2-scale 20 T lifetime."),
    RemodelerAccess(pool=suv39h1).named("suv39h1_access"),
    RemodelerAccess(pool=occupied).named("stk38_occupancy_access"),
    bind, recruit, writer,
)
