"""P41595. At fixed serotonin and PMAT input compare GNA11
turnover and HTR2C occupancy across HTR2B supply. Count one
ligand per occupied site and preserve GNA11 across GDP, GTP
and downstream binding. Separate receptor abundance from the
common nucleotide exchange and reset machinery.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_htr2c as ref
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HtrTwoB(ref.SerotoninGq):
    source = (
        "PMID 18703043 human HTR2B Gq/11 response in CHO cells. "
        "Use serotonin alone with 1 T encounter at 3 U, 2 T "
        "residence and unit-input 1/T exchange as in l06_htr2c. "
        "Match rates as a comparison assumption, leaving receptor "
        "reserve and downstream calcium amplification unspecified."
    )


free = cell.stock(cytosol, "surface_htr2b", U)
occupied = cell.stock(cytosol, "serotonin_htr2b", U)
parts: tuple[Component, ...] = (
    HtrTwoB(ligand=ref.agonist, receptor=free, complex_=occupied, inactive=ref.resting,
            switched=ref.active, donor=ref.gtp, displaced=ref.gdp,
            on_rate=(1 / 3) / (U * T), off_rate=0.5 / T),
    Access(pool=free).named("htr2b_surface_access"),
    synthesis(free, 0 * U / T, source="Optional HTR2B surface delivery."),
    degradation(free, 0.1 / T, source="Match free HTR2C 10 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, occupied: 0 * U}
