"""P28335. At matched extracellular serotonin and HTR4,
vary HTR2C abundance. Compare Gs activation with GNA11-GTP
available to PLC. Count one serotonin per occupied HTR2C and
one free GDP released per GTP captured. Keep RGS3 reset shared.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_htr3a import agonist
from runs.contributions.l06_spx import SpexinSignal, active, resting, gtp, gdp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerotoninGq(SpexinSignal):
    source = (
        "PMID 18703043 GO:0001587. Use GNA11 as the Gq family "
        "representative. Borrow HTR4 1 T binding at 3 U serotonin "
        "and 2 T residence to isolate receptor availability. "
        "Assume unit exchange like GALR2, negligible constitutive "
        "activity in the selected cohort and no editing resolution."
    )


free = cell.stock(cytosol, "surface_htr2c", U)
occupied = cell.stock(cytosol, "serotonin_htr2c", U)
parts: tuple[Component, ...] = (
    SerotoninGq(ligand=agonist, receptor=free, complex_=occupied, inactive=resting,
                switched=active, donor=gtp, displaced=gdp, on_rate=(1 / 3) / (U * T), off_rate=0.5 / T),
    Access(pool=free).named("htr2c_surface_access"),
    synthesis(free, 0 * U / T, source="Optional accessible surface input."),
    degradation(free, 0.1 / T, source="Borrow free CRHR1 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, occupied: 0 * U}
