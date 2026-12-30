"""Compete with ER glucosylation and glycogen synthesis for UDP-glucose.

Compare UGGT2 product and HAS1 extension at fixed UDP-glucose, client
and UDP-GlcNAc inputs with oxidation disabled. One hexose equivalent
passes to UDP-glucuronate and two NAD equivalents change redox state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l01_has1 import uronate
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_glycogen import udp_glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlucoseDehydrogenase(Component):
    source = (
        "R03 O60701 GO:0003979 RHEA:23596, PMID 15247292 human UGDH "
        "coenzyme binding. Pool competent oligomers by active site. "
        "Lump both oxidations into one event with two sequential NAD "
        "requirements. Use two equal illustrative saturation factors "
        "with 1 U half levels and linear UDP-glucose dependence. Choose "
        "0.5/T at unit inputs so NAD demand is 1 U/T. Assume buffered "
        "water and protons, absent feedback and no released intermediate."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    uronate: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    _availability = nad / (nad + 1 * U)
    oxidize = cycle(rate=activity * enzyme * sugar * _availability * _availability,
                    per_cycle=[move(1, sugar, uronate), move(2, nad, nadh)],
                    publish_extent=True)


enzyme = cell.stock(cytosol, "active_ugdh_sites", U)
route = GlucoseDehydrogenase(enzyme=enzyme, sugar=udp_glucose, uronate=uronate, nad=nad, nadh=nadh)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume unit steady competent UGDH including assembly.")
loss = degradation(enzyme, 0.1 / T, source="Borrow synthetic 10 T lifetime from HAS1.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U}


# UGDH (UniProt O60701, RHEA:23596) supplies the cytosol pool read by GlucoseDehydrogenase.
# Delay cytosolic competence by one effective folding step. Direct one chain to the free
# pool before assembly of 6 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "UGDH", enzyme, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
