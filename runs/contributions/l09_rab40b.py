"""Conditional RAB40B–CRL5 transfer on EPLIN.

Q12829 RHEA:19669. PMID 33999101 supports EPLIN as a Rab40
effector and Rab40-dependent ubiquitination in human cells.
PMC8455146 motivates separating nucleotide-independent CUL5
association from GTP-dependent effector access. Assume rapid
Elongin-assisted sampling of active CUL5 by both forms. Keep
modified EPLIN intact without assigning a degradation route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_ube2f import active
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Rab40Cycle(Component):
    source = (
        "Borrow RAB37 unit loading and hydrolysis rates with rapid "
        "GDP release and buffered water and protons. Assume one "
        "precharged donor package per client. Unit transfer scale "
        "at unit RAB40B-GTP, CUL5 and donor amounts. Nucleotide "
        "hydrolysis can occur independently of tagging."
    )
    idle: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * U * T), nonnegative=True)
    load = cycle(rate=exchange * idle * gtp, per_cycle=[move(1, idle, loaded), spend(1, gtp)])
    reset = cycle(rate=hydrolysis * loaded,
                  per_cycle=[move(1, loaded, idle), form(1, gdp), form(1, pi)], publish_extent=True)
    tag = cycle(rate=transfer * ligase * loaded * client * donor,
                per_cycle=[move(1, client, marked), spend(1, donor)], publish_extent=True)


idle = cell.stock(cytosol, "exchange_ready_rab40b", U)
loaded = cell.stock(cytosol, "rab40b_gtp", U)
client = cell.stock(cytosol, "accessible_eplin", U)
marked = cell.stock(cytosol, "ubiquitinated_eplin", U)
route = Rab40Cycle(idle=idle, loaded=loaded, gtp=gtp, gdp=gdp, pi=phosphate_c,
                   ligase=active, client=client, donor=donor, marked=marked)
parts: tuple[Component, ...] = (
    route, Access(pool=idle).named("rab40b_access"),
    synthesis(idle, 0 * U / T, source="Optional local RAB40B pulse."),
    degradation(idle, 0.1 / T, source="Borrow idle RAB37 10 T lifetime."),
)
# Compare FEM1A donor access at matched NEDD8 input and positive client
# pulses. Count loaded in both guanine and RAB40B balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in (idle, loaded, client, marked)}
