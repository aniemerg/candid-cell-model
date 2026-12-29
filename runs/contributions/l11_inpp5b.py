"""Supply a small Golgi PI(4,5)P2 pulse with ER cholesterol and ARF1-GTP.

Compare OSBP outward transfer with and without INPP5B. Count Golgi
bisphosphate, both PI4P pools and SAC1 product for the lipid balance.
Each INPP5B hydrolysis liberates the 5-phosphate alone.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_gbf1 import rab
from runs.contributions.l11_osbp import pip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiFivePhosphatase(Component):
    source = (
        "P32019 RHEA:22764 PMID 7721860, PMID 17956944 Rab-dependent "
        "early secretory targeting, PMC2768721 Rab1 interaction. Assume "
        "rapid dilute recruitment indexed by free RAB1B-GTP, 1 U half "
        "response, negligible sequestration, fast Golgi leaflet mixing "
        "to OSBP and buffered water. Choose 1/T at unit enzyme and "
        "saturating recruitment on the illustrative OCRL scale."
    )
    enzyme: Stock = reads_amount(U)
    cue: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * cue / (1 * U + cue) * bis,
                      per_cycle=[move(1, bis, four), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "golgi_recruitable_inpp5b", U)
bis = cell.stock(cytosol, "golgi_pi45p2", U)
route = GolgiFivePhosphatase(enzyme=active, cue=rab, bis=bis, four=pip, pi=phosphate_c)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced supply at unit stock.")
loss = degradation(active, 0.05 / T, source="Borrow OCRL illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, bis: 0 * U}
