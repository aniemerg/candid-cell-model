"""At fixed immature eIF5A pulse more DHPS diverts spermidine from
VPAT. Added diaminopropane can reverse the transfer. Count one eIF5A
backbone and one four-carbon group throughout, plus one three-carbon
group in either spermidine or diaminopropane. Stop before hydroxylation.
Keep this precursor cohort separate from l06_eif5a's mature supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_putrescine import spermidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DeoxyhypusineFormation(Component):
    source = (
        "P49366 RHEA:33299 PMID 30661771. Human reverse transfer "
        "demonstrated in vitro (PMID 12788913). Assume bound NAD "
        "recycled within each complete turn and no competing acceptors. "
        "Use equal illustrative dilute coefficients in both directions "
        "for a 1 T exchange scale at unit stocks, unknown equilibrium."
    )
    enzyme: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    diamine: Stock = reads_amount(U)
    forward = parameter(1 / (U * U * T), nonnegative=True)
    reverse = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=forward * enzyme * lysine * donor,
                     per_cycle=[move(1, lysine, deoxy), move(1, donor, diamine)],
                     publish_extent=True)
    recover = cycle(rate=reverse * enzyme * deoxy * diamine,
                    per_cycle=[move(1, deoxy, lysine), move(1, diamine, donor)],
                    publish_extent=True)


class AbortiveCleavage(Component):
    source = (
        "MAR06966, human DHPS PMID 9188485 and rat PMID 2108161. "
        "Track only attempts missing the acceptor. Assume 0.01/T "
        "at unit donor, suppressed by eIF5A1 at 0.08 U (rat apparent "
        "Km 0.08 µM at 1 µM/U). Restrict to negligible eIF5A2 input. "
        "Collapse bound dehydrospermidine into imine plus diamine. "
        "Allow recovery before hydrolysis per reversible transfer "
        "(PMID 12788913), without assuming reuptake of free pyrroline. "
        "Assume comparable 1 T release and recovery at unit partners. "
        "Exchange bound NADH for NAD+ on release. Buffer H+ and water."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    leakage = parameter(0.01 / (U * T), nonnegative=True)
    reversal = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=leakage * free * donor / (1 + acceptor / (0.08 * U)),
                    per_cycle=[move(1, free, bound), move(1, donor, three)])
    recapture = cycle(rate=reversal * bound * three,
                      per_cycle=[move(1, bound, free), move(1, three, donor)])
    release = cycle(rate=exchange * bound * nad,
                    per_cycle=[move(1, bound, free), move(1, nad, nadh), form(1, four)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_nad_dhps", U)
imine = cell.stock(cytosol, "dhps_nadh_butylimine", U)
pyrroline = cell.stock(cytosol, "delta1_pyrroline", U)
precursor = cell.stock(cytosol, "lysine_eif5a_precursor", U)
deoxy = cell.stock(cytosol, "deoxyhypusinated_eif5a", U)
diamine = cell.stock(cytosol, "diaminopropane_1_3", U)
route = DeoxyhypusineFormation(enzyme=active, lysine=precursor, deoxy=deoxy,
                               donor=spermidine, diamine=diamine)
parts: tuple[Component, ...] = (
    route,
    AbortiveCleavage(free=active, bound=imine, donor=spermidine, acceptor=precursor,
                     three=diamine, four=pyrroline, nad=nad, nadh=nadh),
    Access(pool=active).named("free_dhps_access"),
    Access(pool=imine).named("dhps_imine_access"),
    synthesis(active, 0.05 * U / T, source="Assume holoenzyme replacement at 1 U."),
    degradation(active, 0.05 / T, source="Borrow illustrative 20 T eIF5A lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, precursor: 0 * U, deoxy: 0 * U, diamine: 0 * U,
    imine: 0 * U, pyrroline: 0 * U,
}
