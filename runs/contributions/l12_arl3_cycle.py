"""O75695. PMID 26551564 identifies ARL13B as ciliary ARL3 GEF.
doi:10.1038/nsmb.1396 establishes direct RP2 stimulation of ARL3
hydrolysis. Resolve only free switch returning to the base here.
Keep UNC119B ternary and PDE6D recycling separate. Treat untethered
ARL13B as exchange competent with fixed own nucleotide occupancy.
Assume rapid soluble nucleotide exchange with cytosol, buffered water
and GTP-rich conditions for directional loading.

Compare successive NPHP3 deliveries after an initial GDP pulse with
and without free ARL13B. INPP5E retention draws that same GEF pool.
Count captured toward RP2, ARL3 and bound GTP. A completed free cycle
returns both proteins and converts one GTP to GDP plus phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_arl13b import anchor
from runs.contributions.l01_pde6d import switch, inactive
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_unc119b import rp2
from runs.nuclear_inventory import cell


class SwitchCycle(Component):
    source = __doc__
    gef: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Match PDE6D unit-input encounter for exchange. Assume half
    # the UNC119B RP2 capture rate for base access, retaining its
    # 0.5 T combined hydrolysis and release interval.
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    activate = cycle(rate=exchange * gef * inactive * gtp,
                     per_cycle=[move(1, inactive, active), move(1, gtp, gdp)], publish_extent=True)
    encounter = cycle(rate=bind * active * gap,
                      per_cycle=[move(1, active, captured), spend(1, gap)])
    hydrolyze = cycle(rate=turnover * captured,
                      per_cycle=[move(1, captured, inactive), form(1, gap), form(1, pi)],
                      publish_extent=True)


captured = cell.stock(cilium, "rp2_arl3_gtp", U)
parts: tuple[Component, ...] = (
    SwitchCycle(gef=anchor, gap=rp2, active=switch, inactive=inactive,
                captured=captured, gtp=gtp, gdp=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {captured: 0 * U}
