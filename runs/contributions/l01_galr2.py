"""Add extracellular galanin to the existing spexin-responsive GALR2.

O43603, PMID 9832121 supports PLC coupling. PMID 24517231 supports
spexin agonism at the galanin receptor. Model competition at one
effective surface site. Assume the same GNA11 coupling as l06_spx.
No second receptor supply, peptide synthesis or new PLC chemistry.

Compare spexin-bound receptor and GNA11 exchange at matched initial
spexin with variable galanin. Count both ligand complexes plus free
GALR2 and include both exchange extents in the GTP balance.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_spx import SpexinSignal, free
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_rgs3 import active, resting
from runs.contributions.l12_npy2r import Y2Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GalaninExchange(SpexinSignal):
    source = (
        "Borrow spexin kinetics to isolate competition at equal "
        "efficacy. Assume 1 U free ligand at half occupancy, 1 T "
        "residence and unit-input 1/T exchange. Share surface "
        "receptors at 2/T as in Y2."
    )


outside = cell.stock(cytosol, "galanin_outside", U)
bound = cell.stock(cytosol, "galanin_galr2", U)
parts: tuple[Component, ...] = (
    Y2Access(receptor=free).named("galr2_access"),
    GalaninExchange(ligand=outside, receptor=free, complex_=bound, inactive=resting,
                    switched=active, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {outside: 0 * U, bound: 0 * U}
