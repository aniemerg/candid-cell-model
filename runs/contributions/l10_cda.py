"""At matched NT5C3A supply compare the UCK2 split and ammonium
availability with and without active CDA. One cytidine supplies one
uridine and one ammonium. Only the free cytosolic nucleoside participates.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_nt5c import durd
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dck import dc
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l11_nt5c3a import cytidine
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytidineHydrolysis(Component):
    source = (
        "Human-GEM MAR04580, P32320, RHEA:16070. Human wild-type "
        "tetramer CDA reference cytidine Km 39 micromolar PMC3020594, "
        "scaled at 100 micromolar/U as in l10_uck2. Count competent "
        "zinc-loaded sites. Assume 1/T turnover matching UCK2 for "
        "comparison. Buffer water and protons, pool ammonia as NH4+."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    # MAR04514 RHEA:13434. PMC3020594 wild-type deoxycytidine Km
    # also 39 micromolar, Vmax 45 vs 68.3 U/mg for cytidine. Assume
    # competing substrates. Count one ammonium per combined event,
    # with deoxyuridine available to TK1 at the expense of DCK.
    deoxy: Stock = reads_amount(U)
    deoxy_product: Stock = reads_amount(U)
    km = parameter(0.39 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * active / (km + substrate + deoxy)
    divert = cycle(
        rate=_rate * (45 / 68.3) * deoxy,
        per_cycle=[move(1, deoxy, deoxy_product), form(1, nitrogen)], publish_extent=True,
    )
    deaminate = cycle(
        rate=_rate * substrate,
        per_cycle=[move(1, substrate, product), form(1, nitrogen)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_cda_sites", U)
route = CytidineHydrolysis(active=active, substrate=cytidine, product=uridine, nitrogen=ammonium,
                           deoxy=dc, deoxy_product=durd)
parts: tuple[Component, ...] = (
    route, Access(pool=dc).named("cytosolic_deoxycytidine_access"),
    synthesis(active, 0.05 * U / T, source="Assume steady assembly at 1 U active sites."),
    degradation(active, 0.05 / T, source="Illustrative 20 T mean lifetime as for other salvage sites."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


# CDA (UniProt P32320, RHEA:16069) supplies the cytosol pool read by CytidineHydrolysis.
# Assume effective cytosolic competence at chain release. Direct one chain to the free pool
# before assembly of 4 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "CDA", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
