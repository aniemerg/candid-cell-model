"""A finite JAM-dependent delivery route for existing mobile PAR3.

Supply JAM sites alongside PAR3 and junction-ready partners. Compare
junction assembly and downstream l08_scrib cargo delivery at fixed
partner supply. Add docked to mobile, cortical and junctional PAR3
for the scaffold balance. The original site-independent route remains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l02_polarity as par
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionHandoff(Component):
    source = (
        "Q8TEW0 GO:0070830 and GO:0005923. PMC2196413 tight junction "
        "studies support JAM recruitment of PAR3. Assume one effective "
        "docking site, followed by release to the resident junction pool "
        "when PARD6G-PRKCI engages. Sites limit simultaneous staging, "
        "not total junction size. Reuse SCRIB-dependent partner access."
    )
    mobile: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    # Match existing PAR3 capture/release. Assume twofold faster local
    # assembly than direct capture at equal partner availability.
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    engagement = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    distribution = share(mobile, capacity=ceiling * mobile, grant=proportional)
    disposition = share(docked, capacity=ceiling * docked, grant=proportional)
    bind = cycle(
        rate=capture * mobile * available,
        per_cycle=[spend(1, mobile), spend(1, available), form(1, docked)],
    )
    release = cycle(
        rate=escape * docked,
        per_cycle=[spend(1, docked), form(1, mobile), form(1, available)],
    )
    assemble = cycle(
        rate=engagement * docked * partners,
        per_cycle=[spend(1, docked), spend(1, partners), form(1, junction), form(1, available)],
        publish_extent=True,
    )


available = cell.stock(cytosol, "jam_par3_sites", U)
docked = cell.stock(cytosol, "jam_bound_par3", U)
route = JunctionHandoff(
    mobile=par.par3, available=available, docked=docked, partners=par.partners, junction=par.junction,
)
parts: tuple[Component, ...] = (route,)
# Optional pre-existing sites with negligible turnover over the pulse.
start: dict[Stock, Quantity] = {available: 0 * U, docked: 0 * U}
