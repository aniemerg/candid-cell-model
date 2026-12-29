"""Q9HCN4, RHEA:19669 and PMID 20855544. Mammalian GPN1/3
association and mutual stability (PMID 25241168) motivate counting
active pairs. Use GTPase-dependent targeting as an effective import
step without asserting that GPN1 is itself the pore receptor.

Pulse already assembled cytosolic Pol II only. Do not also count
these molecules among l02_rpap3.pol_sets, which already includes
delivery. Nuclear arrival supplies the free polymerase used for
promoter loading, pausing and subsequent transcript production.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.accessibility import free
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PolymeraseTargeting(Component):
    source = (
        "Assume permissive import factors and rapid pair recycling. "
        "Budget one GPN1 hydrolysis per successful targeting, without "
        "inferring total GTP cost. Use the RPAP3 unit-input scale of "
        "1 U/T. Water and proton buffered."
    )
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    deliver = cycle(rate=activity * pair * assembled * gtp,
                    per_cycle=[move(1, assembled, nuclear), move(1, gtp, gdp), form(1, pi)],
                    publish_extent=True)


pair = cell.stock(cytosol, "active_gpn1_gpn3", U)
assembled = cell.stock(cytosol, "assembled_pol_ii", U)
route = PolymeraseTargeting(pair=pair, assembled=assembled, nuclear=free,
                            gtp=gtp, gdp=gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(pair, 0.025 * U / T, source="Assume balanced assembly at 0.25 U active pairs."),
    degradation(pair, 0.1 / T, source="Borrow 10 T lifetime from GTPBP4."),
)
start: dict[Stock, Quantity] = {pair: 0.25 * U, assembled: 0 * U}
