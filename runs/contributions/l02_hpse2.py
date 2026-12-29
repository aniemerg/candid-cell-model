"""Q8WWQ2. What can substrate protection alone explain?

PMID 20576607 found full-length Hpa2c binds heparan sulfate and
inhibits heparanase activity in vitro. Physical association with
HPSE also reported, but no catalytic block assigned to that
interaction here. Restrict this test to extracellular substrate
competition. HPSE2 neither consumes a glycosidic bond nor supplies
an active HPSE unit. Retain the original chain on release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l08_sulf1 import original
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HeparanProtection(ProteoglycanRetention):
    source = (
        "Select one accessible shared surface domain on the original "
        "chain and require dissociation for cleavage, editing or uptake. "
        "Assume 1/(U T) capture and 4 T residence as for IGFBP2 "
        "retention. No absolute affinity inferred from heparin assays."
    )


free = cell.stock(cytosol, "external_hpse2c", U)
bound = cell.stock(cytosol, "surface_hs_hpse2c", U)
parts: tuple[Component, ...] = (
    HeparanProtection(core=free, partner=original, bound=bound),
)
# Compare HPSE shedding and FGF2 retention at matched HS input.
# Bound carries one chain and one intact Hpa2c. Closed extracellular pulse.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
