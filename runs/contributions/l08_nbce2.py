"""Q9BY07 RHEA:72215. Human proximal tubule study PMID 26447209
links increased intracellular sodium to apical NBCe2 enrichment.
Represent redistribution from a finite internal pool. Use the curated
1:2 sodium:bicarbonate ratio for this cohort, without generalizing to
other epithelia. Treat the common external bath as apical here, with
basolateral NBCe1-B absent.

Compare CAD use and Na/K pump demand at fixed gradients with or
without recruitment. Count internal and surface sites together with
retirement. Each net entry transfers one Na and two bicarbonates.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_nbce1 import DuctBaseEntry, sodium_in, sodium_out, bicarbonate, outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RenalRecruitment(Component):
    source = (
        "Assume reversible delivery with recruitment half-maximal at "
        "3 U cytosolic sodium. Use 1/T delivery at that reference and "
        "1 T surface residence before retrieval. Allow 2/T shared "
        "surface access for retrieval and retirement."
    )
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    delivery = parameter(2 / T, nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    insert = flow(source=internal, target=surface, rate=delivery * internal * sodium / (sodium + 3 * U))
    retrieve = flow(source=surface, target=internal, rate=recovery * surface)


internal = cell.stock(cytosol, "internal_nbce2", U)
surface = cell.stock(cytosol, "apical_nbce2", U)
delivery = RenalRecruitment(internal=internal, surface=surface, sodium=sodium_in)
# Borrow NBCe1-B symmetric mass action and imposed voltage bias.
route = DuctBaseEntry(carrier=surface, ni=sodium_in, no=sodium_out,
                      bi=bicarbonate, bo=outside).named("renal_nbce2")
parts: tuple[Component, ...] = (
    route, delivery, Access(pool=surface).named("nbce2_surface_access"),
    synthesis(internal, 0 * U / T, source="Optional intracellular reserve."),
    degradation(surface, 0.1 / T, source="Borrow NBCn1 surface lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {internal: 0 * U, surface: 0 * U}
