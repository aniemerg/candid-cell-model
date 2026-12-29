"""O15061 and P11532. Dystrophin can link a synemin-bearing filament.

PMID 16777071 reports binding by human synemin and dystrophin
fragments, and full-length avian synemin evidence. Select exposed
alpha-synemin from a desmin heterofilament. Resolve an alternative
to l01_krt19 anchoring at occupied DAG1. Assume an engaged synemin
site is temporarily unavailable for vinculin because of its location,
without claiming molecular overlap or a particular load capacity.

Vary dystrophin with matched alpha-synemin sites. Compare vinculin
retention and keratin anchoring. Count one synemin footprint in a
preexisting filament and one dystrophin, DAG1 pair and laminin-211
per tether. All return on dissociation. No new filament mass.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_krt19 import KeratinAnchor
from runs.contributions.l01_synm import site
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dystrophin import docked, linker
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DesminAnchor(KeratinAnchor):
    source = (
        "Borrow keratin docking 1/(U² T) at an accessible contact "
        "and 10 T residence, without inferring preference between filaments."
    )


held = cell.stock(cytosol, "synemin_dystrophin_dag1_lm211", U)
parts: tuple[Component, ...] = (
    DesminAnchor(site=site, surface=docked, protein=linker, anchored=held),
    Access(pool=site).named("alpha_synemin_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
