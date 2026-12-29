"""Compare IP3 formation and DAG phosphorylation at matched
pituitary receptor pulses while varying recycling. Count free,
occupied and internal receptors. Count ligand outside, occupied
and retired. No assignment of FSH as a GnRHR ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_bdkrb2 as b
from runs.contributions.l01_mchr2 import bound as mch
from runs.contributions.l06_p2ry2 import bound as utp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GnRHResponse(Component):
    source = (
        "P30968 PMID 8386108 receptor function. PMID 18039780 "
        "mammalian type I slow constitutive internalization. Apply "
        "equal 0.1/T retrieval hazards to empty and occupied receptor, "
        "one fifth the borrowed P2Y2 off rate. Assume rapid ligand "
        "removal on entry, 0.4/T return as in Cubam and no receptor "
        "turnover over this pulse. Borrow P2Y2 unit encounter and "
        "add the marginal Gq/PLC response after B2, MCHR2 and P2Y2. "
        "Gq cycling implicit as in B2."
    )
    surface: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    b2: Stock = reads_amount(U)
    mch: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    ip3: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    retrieval = parameter(0.1 / T, nonnegative=True)
    recycling = parameter(0.4 / T, nonnegative=True)
    bind = cycle(rate=capture * surface * ligand,
                 per_cycle=[move(1, surface, occupied), spend(1, ligand)])
    leave = cycle(rate=release * occupied, per_cycle=[move(1, occupied, surface), form(1, ligand)])
    retrieve = flow(source=surface, target=internal, rate=retrieval * surface)
    uptake = cycle(rate=retrieval * occupied,
                   per_cycle=[move(1, occupied, internal), form(1, retired)], publish_extent=True)
    recycle = flow(source=internal, target=surface, rate=recycling * internal)
    _base = 1 * U + b2 + mch + utp
    _increment = (1 * U) / _base * occupied / (_base + occupied)
    cleave = cycle(rate=b.response.activity * plc * lipid * _increment,
                   per_cycle=[spend(1, lipid), form(1, dag), form(1, ip3)], publish_extent=True)


surface, ligand, occupied, internal, retired = (
    cell.stock(cytosol, name, U) for name in (
        "surface_gnrhr", "outside_gnrh", "gnrh_gnrhr", "recycling_gnrhr", "retired_gnrh",
    )
)
parts: tuple[Component, ...] = (
    GnRHResponse(surface=surface, ligand=ligand, occupied=occupied, internal=internal,
                 retired=retired, b2=b.occupied, mch=mch, utp=utp, plc=b.plc,
                 lipid=b.pip2, dag=b.dag, ip3=b.ip3),
    Access(pool=surface).named("gnrhr_surface_access"),
    Access(pool=occupied).named("gnrhr_occupied_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, ligand, occupied, internal, retired)}
