"""PMID 8609172 syndecan-dependent FGF2 presentation in K562 cells,
PMID 10446183 human macrophage binding. Restrict to a coexpressing
surface patch, one accessible HS site per SDC2. Assume ligand-engaged
cores remain in that patch and cannot recruit other modeled partners
during the pulse. No direct PDZ activation inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_sdc2 import tail
from runs.contributions.l05_sdc1_fgf2 import SyndecanFgfContact, fgf2
from runs.contributions import l05_fgfr1 as receptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Sdc2Presentation(SyndecanFgfContact):
    source = "Borrow SDC1 1/(U T) ligand capture and 2 T residence for mature HS-bearing SDC2."


bound, unit, pair, active, docked = states = tuple(
    cell.stock(cytosol, "sdc2_fgf2_" + label, U)
    for label in ("bound", "fgfr1", "fgfr1_pair", "fgfr1_py766", "fgfr1_plcg1")
)
parts: tuple[Component, ...] = (
    Sdc2Presentation(receptor=tail, matrix=fgf2, bound=bound),
    *(Access(pool=pool).named("sdc2_fgfr1_" + label) for label, pool in (
        ("presentation", bound), ("unit", unit), ("docked", docked),
    )),
    receptor.FgfrOne(receptor=receptor.surface, ligand=bound, unit=unit, pair=pair,
                     active=active, docked=docked, plc=receptor.free, marked=receptor.product,
                     atp=receptor.atp_c, adp=receptor.adp_c).named("sdc2_fgfr1_signal"),
)
# Match l05_fgfr1 stoichiometry and rates, excluding mixed dimers.
# Compare PLCG1 marking at matched FGF2. Count one SDC2 and ligand
# in bound and unit, two each in pair, active and docked.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
