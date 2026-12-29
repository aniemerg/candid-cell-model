"""ROCK2 access to membrane-opened ezrin and cortical attachment.

OPM-O75116-P15311. PMID 9456324 reports direct Rho kinase action
on ERM tails and T567 phosphorylation in cells. PMC2172172 supports
PIP2 binding before phosphorylation and actin engagement. Transfer
family activity to ROCK2 without exclusivity. Resolve a short apical
pulse with no ezrin turnover. Hepatocyte total-protein half-lives
(PMID 29449567) cannot calibrate this cohort or dimensionless time.

Vary RhoA-GTP at fixed ezrin and compare PLC substrate and cortical
filament availability. Every membrane state retains one effective
PIP2, the latter two one ATP-derived phosphate and the tether one
ACTB unit of existing polymer. No extra actin assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_rock2 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EzrinTether(Component):
    source = (
        "Borrow CRMP2 low-load ROCK2 rate, 1 U signal half-scale and "
        "MYPT1 4 T reset with implicit phosphatase. Assume ordered "
        "reversible attachment with 1 T encounters at unit input, "
        "2 T residence and 2/T intermediate allocation. Water buffered."
    )
    rock: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    docking = share(docked, capacity=ceiling * docked, grant=proportional)
    marks = share(marked, capacity=ceiling * marked, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    decay = parameter(0.25 / T, nonnegative=True)
    dock = cycle(rate=bind * free * lipid, per_cycle=[move(1, free, docked), spend(1, lipid)])
    leave = cycle(rate=off * docked, per_cycle=[move(1, docked, free), form(1, lipid)])
    write = cycle(rate=activity * rock * rho * docked * atp / (1 * U + rho),
                  per_cycle=[move(1, docked, marked), move(1, atp, adp)], publish_extent=True)
    clear = cycle(rate=decay * marked, per_cycle=[move(1, marked, docked), form(1, pi)])
    attach = cycle(rate=bind * marked * actin,
                   per_cycle=[move(1, marked, tether), spend(1, actin)], publish_extent=True)
    detach = cycle(rate=off * tether, per_cycle=[move(1, tether, marked), form(1, actin)])


free, docked, marked, tether = (
    cell.stock(cytosol, name, U) for name in (
        "mobile_ezrin", "ezrin_pip2", "ezrin_pip2_pthr567", "ezrin_pip2_pthr567_actb",
    )
)
parts: tuple[Component, ...] = (
    EzrinTether(rock=kinase, rho=signal, lipid=pip2, actin=filament,
                free=free, docked=docked, marked=marked, tether=tether,
                atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, marked, tether)}
