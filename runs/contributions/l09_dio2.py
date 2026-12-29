"""OPM-P60604-Q92813. PMC1951476 links substrate turnover to
reversible D2 dimer inhibition by ubiquitination with WSB1, UBC7
and VDU1. Track one regulatory ubiquitin equivalent per inhibited
dimer on the cytosolic ER face, leaving subsequent chain extension
and ER extraction outside this short pulse. Compare THRA capture
with fixed T4 and varying charged UBE2G2. Include tagged D2 in
both ubiquitin and dimer balances. Use DIO1 iodine accounting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_ube2g2 import charged, idle
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dio1 import t4, product, iodide, reduced, oxidized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DimerSwitch(Component):
    source = (
        "PMID 11108274 native human D2 Km(T4) 1.4 nM at the DIO1 "
        "scale of 1 micromolar/U. Borrow DIO1 reductant proxy and "
        "unit turnover. Assume one post-catalytic exposure per T3, "
        "relaxing in 1 T. Substitute dynamic encounters for persistent "
        "association. Borrow CRL transfer rate at unit WSB1 complex "
        "and UBC7 and assume matching rescue at unit USP33."
    )
    ready: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    t3: Stock = reads_amount(U)
    iodine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    e2ub: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    dub: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(
        rate=turnover * ready * donor * hormone / (hormone + 0.0014 * U),
        per_cycle=[move(1, ready, exposed), move(1, hormone, t3),
                   move(1, donor, acceptor), form(1, iodine)], publish_extent=True,
    )
    relax = flow(source=exposed, target=ready, rate=reset * exposed)
    inhibit = cycle(rate=transfer * ligase * exposed * e2ub,
                    per_cycle=[move(1, exposed, inactive), move(1, e2ub, e2)])
    rescue = cycle(rate=cleavage * dub * inactive,
                   per_cycle=[move(1, inactive, ready), form(1, ub)])


ready = cell.stock(cytosol, "er_face_active_dio2_dimer", U)
exposed = cell.stock(cytosol, "postcatalytic_dio2_dimer", U)
inactive = cell.stock(cytosol, "ub_dio2_dimer", U)
ligase = cell.stock(cytosol, "er_face_assembled_crl5_wsb1", U)
dub = cell.stock(cytosol, "er_face_active_usp33", U)
parts: tuple[Component, ...] = (
    DimerSwitch(ready=ready, exposed=exposed, inactive=inactive, hormone=t4, t3=product,
                iodine=iodide, donor=reduced, acceptor=oxidized, ligase=ligase,
                e2ub=charged, e2=idle, dub=dub, ub=ubiquitin),
    Access(pool=ready).named("dio2_ready_access"),
    Access(pool=exposed).named("dio2_exposed_access"),
    *(synthesis(pool, 0 * U / T, source="Conditional ER-face pulse only.")
      for pool in (ready, ligase, dub)),
    *(degradation(pool, 0.05 / T, source="Borrow DIO1 free lifetime for supplied pools.")
      for pool in (ready, ligase, dub)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ready, exposed, inactive, ligase, dub)}
