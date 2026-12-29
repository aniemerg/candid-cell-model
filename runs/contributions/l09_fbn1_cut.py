"""R-HSA-2485148. PMID 10229672 reports recombinant fibrillin-1
cleavage and disruption of isolated microfibrils. Select MMP2 and
MMP12. Compare alpha5-beta1 engagement at fixed talin supply.
Use extracellular fibrillin sites only, excluding ER reporters.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_mmp12 import active as macrophage
from runs.contributions.l02_mmp15 import active as gelatinase
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fbn1 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MicrofibrilDisruption(CollagenaseThree):
    source = (
        "Assume one site unavailable per local disruption, regardless "
        "of whether the integrin-binding motif survives. Limit access "
        "to vacant sites. Borrow 1/(U T) capture and 5 T residence "
        "from collagen turnover, assuming equal rates pending data."
    )


disrupted = cell.stock(cytosol, "matrix_disrupted_fibrillin1_sites", U)
two = cell.stock(cytosol, "matrix_mmp2_fibrillin1_sites", U)
twelve = cell.stock(cytosol, "matrix_mmp12_fibrillin1_sites", U)
parts: tuple[Component, ...] = (
    Access(pool=sites).named("fibrillin1_free_site_access"),
    *(MicrofibrilDisruption(free=e, substrate=sites, held=h, product=disrupted).named(label)
      for label, e, h in (("fbn1_mmp2", gelatinase, two), ("fbn1_mmp12", macrophage, twelve))),
)
# Add both held forms and disrupted sites to the existing free and occupied total.
start: dict[Stock, Quantity] = {s: 0 * U for s in (disrupted, two, twelve)}
