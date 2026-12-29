"""Q6ZVN8. PMC2819367 biosensor estimate about 140 nM for
monomeric HJV on immobilized BMP2. PMID 17607365 soluble HJV-Fc
antagonism motivates receptor exclusion, extrapolated to soluble
monomer here. Assume one encounter disables one ligand dimer.
Compare l01_neo1 presentation and ALK3 assembly at fixed surface
HJV. Use an independent soluble ectodomain pulse of unknown origin.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l06_sostdc1 import bmp2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleHemojuvelin(MatrixContact):
    source = (
        "Assume 100 nM/U in the extracellular reference volume. "
        "With unit association 1/(U T), set off-rate 1.4/T to match "
        "the isolated monomer midpoint. No Fc avidity multiplier."
    )


free = cell.stock(cytosol, "soluble_hjv", U)
held = cell.stock(cytosol, "soluble_hjv_bmp2", U)
parts: tuple[Component, ...] = (
    SolubleHemojuvelin(receptor=free, matrix=bmp2, bound=held, release=1.4 / T),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
