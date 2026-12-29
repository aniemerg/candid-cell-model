"""A second, optional Rag heterodimer cohort competes for FLCN-FNIP.

Q9NQL2 RHEA:19669. PMID 24095279 supports the obligate A/B–C/D
pairing and FLCN-FNIP GAP action on the C/D partner. Track a separate
lysosomal A/B–D pulse with inert A/B nucleotide, outside the fixed
A/B–C recruitment population in l11_rragc. Compare RagC-GDP and
mTORC1 recruitment as D occupies GAP. This isolates competition for
GAP. Recruitment by D-containing pairs is in l09_ragulator_ragbd.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_rragc import gap
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RagDExchange(Component):
    source = (
        "Borrow RagC reload at 1 U GTP and split its 1 T unit-GAP "
        "turnover equally between capture and hydrolysis. Assume "
        "committed encounters and stable pairs. Buffer H+ and water."
    )
    gap: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    exchange = parameter(0.4 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * loaded * gap, per_cycle=[move(1, loaded, bound), spend(1, gap)])
    hydrolyze = cycle(rate=turnover * bound,
                      per_cycle=[move(1, bound, resting), form(1, gap), form(1, pi)],
                      publish_extent=True)
    reload = cycle(rate=exchange * resting * donor,
                   per_cycle=[move(1, resting, loaded), spend(1, donor), form(1, displaced)])


loaded = cell.stock(cytosol, "lysosomal_rag_ab_d_gtp", U)
bound = cell.stock(cytosol, "flcn_fnip_rag_ab_d_gtp", U)
resting = cell.stock(cytosol, "lysosomal_rag_ab_d_gdp", U)
route = RagDExchange(gap=gap, loaded=loaded, bound=bound, resting=resting,
                     donor=gtp, displaced=gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=gap).named("flcn_fnip_access"),
    # Reload here and Ragulator docking in l09_ragulator_ragbd both draw on it.
    Access(pool=resting).named("l09_rag_ab_d_gdp_access"),
)
# Closed heterodimer cohort as for C. Bound holds one GAP and GTP.
# Supply loaded or resting dimers with their own bound nucleotide.
start: dict[Stock, Quantity] = {loaded: 0 * U, bound: 0 * U, resting: 0 * U}
