"""Insulin-responsive AKT, TSC displacement and cap-bound 4E-BP1.

OPM-P01308-Q13541 records an upstream hormone. PMID 11146653 reports
an ATM-associated response. Resolve a distinct supported route via
Akt-dependent TSC2 phosphorylation and loss of access to lysosomal
Rheb (PMID 24529379). Count one effective transferred phosphate for
displacement, omitting unresolved multisite costs. Reuse the existing
Rheb and Rag controls of mTORC1. No direct insulin catalysis.

PMID 11691836 supports hierarchical 4E-BP1 phosphorylation. Supply a
Thr37/46-primed cohort. Follow Thr70 then Ser65 on cap-associated
protein, using mTORC1 activity as the effective driver of both steps.
Assume only the final combined state dissociates rapidly. Basal escape
remains possible before Thr70. No dephosphorylation during the pulse.

Supply insulin-responsive inputs as in l05_ins_eif4b and nutrient-ready
Rags. Compare matched MAP1B cap inputs with or without TSC displacement.
Count cap in both bound states, one 4E-BP1 across free, bound and
released states, and displaced TSC alongside available Rheb GAP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l05_cap import cap
from runs.contributions.l06_gator import active as mtor
from runs.contributions.l09_rheb import gap
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CapDerepression(Component):
    source = (
        "Match l05_cap association and basal dissociation. Use effective "
        "1/T phosphorylation at unit active kinase and ATP as in eIF4B. "
        "Allow 2/T GAP access shared with retirement. Treat displaced "
        "complex as protected over the pulse."
    )
    akt: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    mtor: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(gap, capacity=ceiling * gap, grant=proportional)
    displacement = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _rate = activity * mtor * atp
    withdraw = cycle(rate=displacement * akt * gap * atp,
                     per_cycle=[move(1, gap, displaced), move(1, atp, adp)], publish_extent=True)
    inhibit = cycle(rate=association * primed * cap, per_cycle=[move(1, primed, bound), spend(1, cap)])
    escape = cycle(rate=off * bound, per_cycle=[move(1, bound, primed), form(1, cap)])
    thr70 = cycle(rate=_rate * bound, per_cycle=[move(1, bound, marked), move(1, atp, adp)], publish_extent=True)
    ser65 = cycle(rate=_rate * marked,
                  per_cycle=[move(1, marked, released), move(1, atp, adp), form(1, cap)], publish_extent=True)


displaced, primed, bound, marked, released = (
    cell.stock(cytosol, name, U) for name in (
        "phospho_tsc_off_lysosome", "primed_eif4ebp1", "map1b_eif4e_primed_4ebp1",
        "map1b_eif4e_thr70_4ebp1", "released_hyperphosphorylated_4ebp1",
    )
)
route = CapDerepression(akt=akt, gap=gap, displaced=displaced, mtor=mtor, cap=cap,
                        primed=primed, bound=bound, marked=marked, released=released, atp=atp_c, adp=adp_c)
# Owner policy: lysosomal return (l06_tsc_return) and 14-3-3 capture (l06_ddit4l) both take displaced TSC.
# mTORC1 held by TM4SF5 (l09_tm4sf5_4ebp1) also draws on both cap-bound 4E-BP1 states.
parts: tuple[Component, ...] = (
    route, Access(pool=displaced).named("phospho_tsc_off_lysosome_access"),
    Access(pool=bound).named("map1b_eif4e_primed_4ebp1_access"),
    Access(pool=marked).named("map1b_eif4e_thr70_4ebp1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (displaced, primed, bound, marked, released)}
