"""Q9P0P8 and Q9H3J6, PMID 33243891, PDB 7A5H.
Use one MTRES1 per MTRFR at the split 39S substrate.
Resolve an additional supply cohort before ribosome binding,
without claiming stable pairing away from the ribosome.
MTRES1 provides recruitment capacity. Assign peptidyl-tRNA
hydrolysis to MTRFR as in l03_mtrfr, not to MTRES1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mtrfr import pair
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class RescueSupply(Component):
    source = (
        "Assume the same dilute unit capture time as 39S "
        "recruitment. After reservation use l03_mtrfr paired "
        "turnover. Ignore other MTRES1 functions in this pulse."
    )
    reader: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    reserve = cycle(rate=k * reader * hydrolase,
                    per_cycle=[spend(1, reader), spend(1, hydrolase), form(1, available)],
                    publish_extent=True)


reader = cell.stock(matrix, "free_mtres1", U)
hydrolase = cell.stock(matrix, "free_mtrfr", U)
incoming = cell.stock(cytosol, "precursor_mtres1", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("mtres1", incoming, reader)
parts += (
    RescueSupply(reader=reader, hydrolase=hydrolase, available=pair),
    Access(pool=reader).named("mtres1_reservation_access"),
    Access(pool=hydrolase).named("mtrfr_reservation_access"),
    *(degradation(s, 0.1 / T, source="Borrow the existing paired lifetime.")
      for s in (reader, hydrolase)),
)
# At matched split input replace background pair and its supply
# with a hydrolase pulse and variable precursor. Each reservation
# accounts for one of each factor through free and bound pair.
# Follow returned 39S and NDUFAB1 alongside aborted peptide.
start.update({reader: 0 * U, hydrolase: 0 * U, incoming: 0 * U})
