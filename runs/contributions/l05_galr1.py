"""P22466. PDB 7WQ3 supports galanin-GALR1-Gi coupling.
PMID 24517231 distinguishes spexin-responsive GALR2 and GALR3.
Assume an optional GALR1 cohort using Gi2 as the family reporter.
Compare GALR2-GNA11 exchange and spexin binding at equal peptide
inputs. Count galanin free and across three occupied receptor pools.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_galr3 import GalR3Exchange, galanin, resting, active, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GalaninOne(GalR3Exchange):
    source = (
        "Borrow GALR3 unit-input 1 T encounter, residence and exchange. "
        "Ignore desensitization and trafficking over this closed pulse."
    )


free = cell.stock(cytosol, "surface_galr1", U)
bound = cell.stock(cytosol, "galanin_galr1", U)
parts: tuple[Component, ...] = (
    GalaninOne(ligand=galanin, receptor=free, complex_=bound, inactive=resting,
               switched=active, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
