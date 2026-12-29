"""Optional cytosolic TPPP2 capture of soluble tubulin.

P59282 GO:0015631 IDA, PMID 17105200. Recombinant human p18
did not cross-link microtubules. Resolve only a soluble encounter.
Assume one intact assembly-ready dimer per bound p18, unavailable
for IFT74 loading or polymer growth until it leaves. Compare both
routes after equal soluble inputs with and without free p18. Include
each complex in dimer and p18 inventories with no nucleotide exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class P18Capture(TransContact):
    source = (
        "Assume a short 0.5 T encounter and association 1/(U T) "
        "without calibrating an affinity. l06_ift74 allocates free dimers."
    )


free = cell.stock(cytosol, "free_tppp2", U)
complexed = cell.stock(cytosol, "tppp2_soluble_tubulin", U)
parts: tuple[Component, ...] = (
    P18Capture(receptor=free, sites=soluble, occupied=complexed, dissociation=2 / T),
    Access(pool=free).named("tppp2_access"),
    synthesis(free, 0 * U / T, source="Use an optional initial p18 pulse."),
    degradation(free, 0.05 / T, source="Assumed 20 T free lifetime, bound protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, complexed: 0 * U}
