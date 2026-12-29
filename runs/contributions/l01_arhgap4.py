"""One accessible ARHGAP4 cohort shared by three Rho-family switches.

P98171. PMID 12414125 reports recombinant rat ARHGAP4 stimulation
of Rac1, Cdc42 and RhoA GTPases in vitro. Transfer substrate scope
to a human cortical cohort with all three accessible. No relative
selectivity inferred. Hepatocyte total ~5370 copies/cell (PMID
35579278) does not specify colocalized active abundance in U.

Vary RAC1-GTP at fixed active GAP and compare CDC42 available to
PAK3 and RhoA available to DIAPH1. Each transfer preserves one
switch molecule and its guanine nucleotide, releasing one phosphate
from bound GTP. No second free GDP release. Water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_arhgap18 import signal, membrane
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_armus import rac
from runs.contributions.l11_fgd5 import gtp, gdp
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SharedRhoGap(Component):
    source = (
        "Assume rapid competitive substrate binding, equal 1 U half "
        "scales and a single 1/T turnover ceiling per active GAP. "
        "Dilute limit matches ARHGAP25."
    )
    enzyme: Stock = reads_amount(U)
    rac: Stock = reads_amount(U)
    rac_off: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    rho_off: Stock = reads_amount(U)
    cdc: Stock = reads_amount(U)
    cdc_off: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _hazard = turnover * enzyme / (1 * U + rac + rho + cdc)
    reset_rac = cycle(rate=_hazard * rac, per_cycle=[move(1, rac, rac_off), form(1, pi)], publish_extent=True)
    reset_rho = cycle(rate=_hazard * rho, per_cycle=[move(1, rho, rho_off), form(1, pi)], publish_extent=True)
    reset_cdc = cycle(rate=_hazard * cdc, per_cycle=[move(1, cdc, cdc_off), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_arhgap4", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional locally accessible GAP input."),
    degradation(active, 0.1 / T, source="Borrow ARHGAP25 10 T lifetime."),
    SharedRhoGap(enzyme=active, rac=rac, rac_off=inactive, rho=signal, rho_off=membrane,
                 cdc=gtp, cdc_off=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {active: 0 * U}
