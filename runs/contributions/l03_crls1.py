"""Q9UJA2 RHEA:32931 PMID 16678169. l01_serac1 owns inner
membrane CRLS1, both PG classes and release of matrix CMP.
Add matrix-side CDP-DAG production. Human Q96BW9 EC 2.7.7.41
reaction and Mg requirement by similarity. Follow unremodeled
donor equivalents without assigning acyl chain selectivity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_serac1 import donor
from runs.contributions.l03_pdpr import mg
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l03_slc25a36 import ctp_m
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembraneCytidylylation(Component):
    source = (
        "Assume rapid Mg exchange at illustrative 1 mM midpoint "
        "(PDPR 1 mM/U), buffered protons and low CTP and lipid "
        "occupancy. Match CRLS1 unit reaction scale at high Mg. "
        "Assume PA already accessible on the matrix leaflet."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=activity * enzyme * lipid * nucleotide * cofactor / (1 * U + cofactor),
        per_cycle=[spend(1, lipid), spend(1, nucleotide), form(1, activated), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_tamm41", U)
pa = cell.stock(matrix, "inner_membrane_phosphatidate", U)
route = MembraneCytidylylation(enzyme=active, lipid=pa, cofactor=mg, nucleotide=ctp_m,
                                activated=donor, released=ppi)
parts: tuple[Component, ...] = (
    # Cytidylylation here and UQCC3 lipid binding in l03_uqcc6 both draw
    # on inner membrane phosphatidate.
    Access(pool=pa).named("inner_membrane_phosphatidate_access"),
    route,
    synthesis(active, 0.05 * U / T, source="Assume delivery balanced at unit TAMM41."),
    degradation(active, 0.05 / T, source="Borrow CRLS1 lifetime of 20 T."),
)
# Start without CDP-DAG. At fixed PA, CTP and PG vary CRLS1 and
# compare CMP return to SLC25A36. Each complete turn yields one
# cardiolipin, one CMP and one PPi while competing with TRNT1.
start: dict[Stock, Quantity] = {active: 1 * U, pa: 0 * U}
