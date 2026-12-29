"""A finite Golgi p24 dimer pulse travels as COPI cargo to the ER.

This resolves p24 return separately from buffered p24 on l12_copi_motor
cargo. Coated carriers withhold ARF1, SEC22B and coatomer from TRIP11,
BET1 assembly and KDEL retrieval respectively. Count loaded, tethered and inbound
in both balances, plus cis and NSF-bound states in SEC22B totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_arf1 as arf, l11_copi as coat
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_bet1 import sec22b
from runs.contributions.l11_er_nsf import ready, cis
from runs.contributions.l11_nrz import nrz, tethered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class P24Return(Component):
    source = (
        "Reactome R-HSA-6811417 oligomeric p24 and ARFGAP1 recruitment, "
        "PMID 18834646 mammalian SEC22B in COPI vesicles. Assume one "
        "p24 dimer, SEC22B, coat capacity and ARF1 switch equivalent per "
        "carrier, no structural copy numbers inferred. Rapid GAP binding "
        "only after NRZ tethering. Borrow l11_copi recognition, uncoating "
        "and transit hazards at 1 U partners. Assume buffered water. ER "
        "acceptor SNAREs feed l11_er_nsf for ATP-dependent reset."
    )
    cargo: Stock = reads_amount(U)
    coatomer: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    inbound: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * U * U * T), nonnegative=True)
    hydrolysis = parameter(1.6 / (U * T), nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    bud = cycle(rate=capture * cargo * coatomer * snare * active,
                per_cycle=[move(1, cargo, loaded), spend(1, coatomer), spend(1, snare), spend(1, active)])
    docking = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=docking * loaded * tether * ready,
                 per_cycle=[move(1, loaded, docked), spend(1, tether), spend(1, ready)], publish_extent=True)
    uncoat = cycle(rate=hydrolysis * gap * docked,
                   per_cycle=[move(1, docked, inbound), form(1, inactive), form(1, phosphate), form(1, coatomer)])
    arrive = cycle(rate=transit * inbound,
                   per_cycle=[move(1, inbound, returned), form(1, cis), form(1, tether)], publish_extent=True)


cargo, loaded, inbound, returned = (
    cell.stock(cytosol, stage + "_p24_dimer", U)
    for stage in ("golgi", "copi_sec22b_arf1", "inbound_sec22b", "returned_er")
)
gap = cell.stock(cytosol, "golgi_active_arfgap1", U)
route = P24Return(cargo=cargo, coatomer=coat.free, snare=sec22b, active=arf.active,
                  inactive=arf.inactive, gap=gap, phosphate=phosphate_c,
                  loaded=loaded, tether=nrz, docked=tethered, inbound=inbound, returned=returned, ready=ready, cis=cis)
supply = synthesis(gap, 0.1 * U / T, source="Assume delivery balances free loss at 1 U.")
loss = degradation(gap, 0.1 / T, source="Borrow 10 T mean GAP lifetime from l11_arf1.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {cargo: 0 * U, loaded: 0 * U, inbound: 0 * U, returned: 0 * U, gap: 1 * U}
