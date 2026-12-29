"""O75410/P10828 and PMID 20078863. Human TACC1 interacts
with thyroid receptors. Transfer the reported TR localization
effect to THRB as a hypothesis. Only a nuclear TACC1 fraction
is supplied, motivated by the F9 chromatin fraction. Assume a
single exchangeable contact prevents exit and releases on T3
capture. Both available forms may use T3. Positive TRE sites buffered. Vary TACC1 at matched shuttling THRB for
THRA competition and SUMO1-dependent CBP capture. Count one
T3 in each new TRE-bound THRB through coactivation. Include both
mobile pools, retained, liganded and all TRE states in THRB totals.

PMC288366, human wild-type TR beta 1 on response elements.
Model T3-favored RXR beta pairing by resolving only the liganded
branch. Assume rapid DNA capture and a stable heterodimer retained
through SUMO1 modification and coactivator exchange. Preloaded
positive TRE cohorts have their own RXR already allocated. Vary
RXRB for free T3, PIAS1 substrate and CBP versus TRIP11 capture.
Count one RXRB in each new positive TRE state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l10_thra as alpha, l10_thrb as beta
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ReceptorRetention(Component):
    source = "Assume 1 T shuttling and borrow THRA 1/(U T) hormone association. Hold ligand after capture."
    outside: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    t3: Stock = reads_amount(U)
    liganded: Stock = reads_amount(U)
    rxrb: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    transport = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=outside, target=nuclear, rate=transport * outside)
    exit_nucleus = flow(source=nuclear, target=outside, rate=transport * nuclear)
    bind = cycle(rate=association * nuclear * t3,
                 per_cycle=[move(1, nuclear, liganded), spend(1, t3)])
    exchange = cycle(rate=association * held * t3,
                     per_cycle=[move(1, held, liganded), spend(1, t3), form(1, scaffold)])
    # Assume 1 T pairing at unit RXRB, matching T3 capture.
    pair = cycle(rate=association * liganded * rxrb,
                 per_cycle=[move(1, liganded, ready), spend(1, rxrb)], publish_extent=True)


rxrb = cell.stock(nucleus, "free_rxrb", U)
liganded = cell.stock(nucleus, "t3_thrb_before_rxrb", U)
outside = cell.stock(cytosol, "mobile_thrb", U)
nuclear, scaffold, held = (
    cell.stock(nucleus, key, U) for key in ("mobile_thrb", "available_tacc1", "tacc1_thrb")
)
parts: tuple[Component, ...] = (
    Access(pool=nuclear).named("nuclear_thrb_access"),
    Access(pool=held).named("tacc1_thrb_access"),
    Access(pool=alpha.t3).named("nuclear_t3_access"),
    CapPartner(cap=nuclear, partner=scaffold, occupied=held,
               association=1 / (U * T)).named("tacc1_thrb_capture"),
    ReceptorRetention(outside=outside, nuclear=nuclear, scaffold=scaffold,
                      held=held, rxrb=rxrb, liganded=liganded, t3=alpha.t3, ready=beta.waiting),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (outside, nuclear, scaffold, held)}

# Closed supplemental cohort over the shuttling pulse.
start.update({rxrb: 1 * U, liganded: 0 * U})
