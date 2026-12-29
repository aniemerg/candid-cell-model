"""At fixed RhoU and GTP-loaded substrate inputs compare PAK4 release,
formin-dependent actin availability and MYO6 transport. Count each
docked pair in both protein totals and one retained GDP plus free Pi
per hydrolysis. Leave RhoU nucleotide occupancy unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount
from runs.contributions.l02_arhgap18 import signal, membrane, phosphate_c
from runs.contributions.l09_rab40a import client, RhoUProtection
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kalrn import rac, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WrchContact(RhoUProtection):
    source = (
        "Q7Z6I6 PMID 21565175 Wrch-1 interaction. Reuse PAK4 binding "
        "geometry only, one GAP per RhoU, assuming exclusive occupancy "
        "with 1 T unit encounter and 2 T dwell. Assume this localizes "
        "GAP activity to accessible membrane substrate, excluding "
        "alternative recruitment in this pulse. No kinase reaction."
    )


class LocalDualGap(Component):
    source = (
        "PMID 21565175 ARHGAP30 specificity for Rac1 and RhoA. "
        "Assume one common active site with 1 U substrate scales "
        "and 1/T turnover as in ARHGAP4. Water buffered. Hepatocyte "
        "7490 copies/cell (PMID 35579278 EV2 Tab3 row 6833) cannot "
        "set membrane-accessible fraction or U."
    )
    docked: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    rho_off: Stock = reads_amount(U)
    rac: Stock = reads_amount(U)
    rac_off: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    _rate = activity * docked / (1 * U + rho + rac)
    reset_rho = cycle(rate=_rate * rho, per_cycle=[move(1, rho, rho_off), form(1, pi)], publish_extent=True)
    reset_rac = cycle(rate=_rate * rac, per_cycle=[move(1, rac, rac_off), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "available_arhgap30", U)
held = cell.stock(cytosol, "rhou_arhgap30", U)
parts: tuple[Component, ...] = (
    WrchContact(kinase=free, client=client, bound=held),
    LocalDualGap(docked=held, rho=signal, rho_off=membrane, rac=rac, rac_off=inactive, pi=phosphate_c),
    Access(pool=free).named("arhgap30_access"),
    synthesis(free, 0 * U / T, source="Optional recruitable ARHGAP30 pulse."),
    degradation(free, 0.1 / T, source="Borrow ARHGAP4 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
