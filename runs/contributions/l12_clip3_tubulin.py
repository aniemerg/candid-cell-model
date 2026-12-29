"""At fixed Golgi delivery vary available tubulin. Compare nonciliary
polymer growth and AKT2 positioning. Each new contact carries one
alpha-beta dimer and one doubly acylated CLIP3. Keep both chains
attached on release and use the shared soluble dimer inventory.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_clip3 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ClipRetention(SkaPairing):
    source = (
        "PMID 15262990, CLIPR-59 preference for soluble tubulin or "
        "small oligomers in vitro and reduced regrowth with the "
        "microtubule-binding domain. Test one soluble dimer per "
        "accessible membrane protein with negligible lattice affinity. "
        "Assume a separate tubulin-occupied membrane fraction unavailable "
        "to AKT2, 1/(U T) capture and 2 T residence as for AKT2 docking."
    )


held = cell.stock(cytosol, "membrane_clip3_tubulin", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("membrane_clip3_access"),
    ClipRetention(first=free, second=soluble, pair=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}
