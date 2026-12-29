"""Complete direct class I insertion without consuming the docking site.

Reactome R-HSA-9603775, PMIDs 15007061 and 20531392. Collapse the
uncertain transfer intermediates into one dissociation. Reuse the
1:1:1 release bookkeeping of PEX3 insertion with PEX3 now the receptor.
Assume the same 1 T mean dwell and stable inserted cargo over the pulse.

With more additional cargo than membrane sites, vary this release rate
and compare repeat recruitment and PEX26 delivery. Count one client
in each of free, loaded, docked and inserted. PEX19 and PEX3 leave
the docked state together and neither remains in inserted cargo.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_pex19 import free
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l08_pex3_release import Pex3Insertion, pex3
from runs.contributions.l08_pmp_dock import docked
from runs.nuclear_inventory import cell


inserted = cell.stock(peroxisome, "inserted_class_i_pmp", U)
release = Pex3Insertion(docked=docked, carrier=free, receptor=pex3,
                        inserted=inserted).named("class_i_pmp_insertion")
parts: tuple[Component, ...] = (release,)
start: dict[Stock, Quantity] = {inserted: 0 * U}
