"""R-HSA-8849881, PMID 16630835. Brain coisolation and hippocampal
clustering support SALM2-associated AMPAR and NMDAR. Resolve mature
local GluA2 and PSD95-retained NR2B cohorts. Treat a SALM2 cluster
slot as exclusive and associations as potentially indirect. Retain
local sodium permeability during AMPAR occupancy. Require release
before diffusion, uptake or scaffold remodeling.

At equal SALM2 vary KIF5C delivery and follow DNM3 recycling and
available PSD95-NR2B. Sum both local AMPAR entry flows. Each contact
holds one receptor unit and one slot. NMDA contact also holds DLG4.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l08_dlg4 import retained
from runs.contributions.l08_gria2 import LocalGlua2, local, outside, sodium_out, sodium_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SalmAssociation(BAF45Binding):
    source = (
        "Borrow PSD95 capture 1/(U T) and 4 T AMPAR residence. Assume "
        "2 T NMDAR residence to illustrate weaker observed association "
        "without estimating microscopic affinity."
    )


free, ampa, nmda = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("salm2_surface_slots", "salm2_local_glua2", "salm2_dlg4_nr2b")
)
parts: tuple[Component, ...] = (
    Access(pool=free).named("salm2_access"),
    SalmAssociation(scaffold=free, partner=local, assembled=ampa, release=0.25 / T).named("salm2_ampa"),
    SalmAssociation(scaffold=free, partner=retained, assembled=nmda).named("salm2_nmda"),
    LocalGlua2(receptors=ampa, ligand=outside, bath=sodium_out, cyt=sodium_in).named("salm2_entry"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
