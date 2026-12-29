"""R-HSA-451377, PMIDs 15994232 and 15331416. IQGAP1 contacts
the cytoplasmic nephrin tail in a junctional complex. Select the
NPHS1 dimer:KIRREL substrate. Assume extracellular KIRREL stays
associated during binding. One effective IQGAP1 contact temporarily
partitions an unmarked dimer from FYN. This is a limiting accessibility
scenario, without inferring that IQGAP1 inhibits FYN in vivo.

At fixed dimer delivery compare FYN marks and NCK-dependent Arp
recruitment with varied membrane IQGAP1. Use six free motif
equivalents per available dimer as in l12_nphs1. This mean-field
estimate cannot resolve mixed phosphorylation on individual dimers.
Include six motifs per held unit in the balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nephrin import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlitIqgap(Component):
    source = "Assume a closed membrane scaffold cohort. Borrow CASK 1 T unit capture and residence."
    scaffold: Stock = reads_amount(U)
    motifs: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=bind * scaffold * motifs / 6,
                 per_cycle=[spend(1, scaffold), spend(6, motifs), form(1, held)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[spend(1, held), form(6, motifs), form(1, scaffold)])


free = cell.stock(cytosol, "junction_iqgap1", U)
held = cell.stock(cytosol, "nphs1_kirrel_iqgap1", U)
parts: tuple[Component, ...] = (
    SlitIqgap(scaffold=free, motifs=sites, held=held),
    Access(pool=sites).named("nephrin_motif_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
