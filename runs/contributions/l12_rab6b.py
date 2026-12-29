"""Q9NRW1. Pulse of RAB6B:GTP carriers reaching a presynaptic region.

PMC7360120, mouse neurons, supports ELKS1 capture of Rab6B-marked
carriers. PMID 24006491 identifies MYO5A binding. Assume alternative
occupancy in this human neuronal scenario, without assigning MYO5A
to long-range axonal transport or identifying vesicle contents.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_rab11b import free
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TerminalCapture(Component):
    source = (
        "Count one RAB6B switch per carrier and one ELKS1 site per "
        "capture. Assume comparable unit encounter rates to RAB11B "
        "but longer ELKS1 residence. At the end of capture lump "
        "GTP hydrolysis with site release and local carrier deposition. "
        "Retain GDP-bound Rab on deposited cargo. No fusion inferred."
    )
    mobile: Stock = reads_amount(U)
    myosin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    engage = cycle(rate=binding * myosin * mobile,
                   per_cycle=[move(1, mobile, held), spend(1, myosin)])
    recycle = cycle(rate=release * held, per_cycle=[move(1, held, mobile), form(1, myosin)])
    tether = cycle(rate=capture * mobile * site,
                   per_cycle=[move(1, mobile, tethered), spend(1, site)])
    deposit = cycle(rate=hydrolysis * tethered,
                    per_cycle=[move(1, tethered, local), form(1, site), form(1, pi)], publish_extent=True)


mobile, held, site, tethered, local = (
    cell.stock(cytosol, name, U) for name in (
        "axonal_rab6b_gtp_carrier", "myo5a_rab6b_carrier", "presynaptic_elks1_sites",
        "elks1_rab6b_carrier", "presynaptic_rab6b_gdp_carrier",
    )
)
route = TerminalCapture(mobile=mobile, myosin=free, held=held, site=site,
                        tethered=tethered, local=local, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
# Vary ELKS1 at fixed incoming cargo and compare RAB11B-dependent return.
# Mobile + held + tethered + local is fixed. Held retains one MYO5A.
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, held, site, tethered, local)}
