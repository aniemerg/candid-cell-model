"""NDRG1-mediated return of an internal E-cadherin cohort.

Q92597, PMC1952073 supports Rab4A effector binding and E-cadherin
recycling. Select AJAP1-associated internal CDH1 as accessible
cargo. Assume the existing AJAP1/CDH1/CTNNB1 contact stays intact
through sorting and returns to the unanchored surface pool. Supply
NDRG1 already competent at PI4P-positive endosomes. Motor energy and
vesicle fusion are implicit in a single delivery step.

Vary NDRG1 at matched EGFR stimulation and Rab4A-GTP. Compare
surface recovery and RABEP2 availability. Count one GTP-Rab4A
and one NDRG1 in both intermediate states, plus a complete contact
in the loaded state. Return Rab4A-GTP to the shared GAP route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ajap1 import internal, contact
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab4a import rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomeRecruitment(TransContact):
    source = "Assume 1/(U T) effector recruitment and 2 T residence before loading."


class CadherinReturn(Component):
    source = (
        "Assume one cargo equivalent per Rab-effector pair, 1 T "
        "loading at unit cargo and 1 T return as in rapid recycling."
    )
    ready: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * ready * cargo, per_cycle=[move(1, cargo, loaded), spend(1, ready)])
    recycle = cycle(rate=transit * loaded,
                    per_cycle=[move(1, loaded, surface), form(1, switch), form(1, effector)],
                    publish_extent=True)


free, ready, loaded = (cell.stock(cytosol, name, U) for name in (
    "endosomal_ndrg1", "rab4a_gtp_ndrg1", "rab4a_ndrg1_ajap1_cdh1_ctnnb1",
))
parts: tuple[Component, ...] = (
    EndosomeRecruitment(receptor=rab, sites=free, occupied=ready),
    Access(pool=ready).named("rab4a_ndrg1_access"),
    CadherinReturn(ready=ready, cargo=internal, loaded=loaded, surface=contact, switch=rab, effector=free),
)
start: dict[Stock, Quantity] = {free: 0 * U, ready: 0 * U, loaded: 0 * U}
