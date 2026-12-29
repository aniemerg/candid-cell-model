"""Q5JU85. PMID 37787765 supports relief of IQSEC2 autoinhibition
by calcium on bound calmodulin. Select an accessible postsynaptic
cohort and the ARF6 substrate (PMID 26793055). Restrict exchange
to this calcium-dependent increment. Assume the shared surface
ARF6 pool reaches the patch. Omit constitutive activity.

Compare ARNO recruitment and PMCA demand at fixed IQSEC2 with
varying NMDAR calcium input. One repaired CaM is sequestered in
each complex and four calcium equivalents only in loaded complex.
Each exchange returns GDP and consumes GTP. Phosphate appears
later during GAP action.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_arap2 import mobile, active
from runs.contributions.l02_msra import repaired
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CalciumExchangeFactor(Component):
    source = (
        "Assume 1 T apo-CaM capture at unit supply and 2 T residence. "
        "Lump calcium binding at first encounter and require unloading "
        "before CaM loss. Borrow TRPV5 loading and release timescales "
        "and l02_arhgap18 unit exchange hazard. Protect bound GEF."
    )
    free: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    quiet: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=association * free * cam,
                    per_cycle=[move(1, free, inhibited), spend(1, cam)])
    detach = cycle(rate=off * inhibited,
                   per_cycle=[move(1, inhibited, free), form(1, cam)])
    activate = cycle(rate=association * inhibited * ca,
                     per_cycle=[move(1, inhibited, loaded), spend(4, ca)], publish_extent=True)
    reset = cycle(rate=off * loaded, per_cycle=[move(1, loaded, inhibited), form(4, ca)])
    load = cycle(rate=exchange * loaded * quiet * donor,
                 per_cycle=[move(1, quiet, signal), move(1, donor, released)], publish_extent=True)


free, apo, loaded = states = tuple(
    cell.stock(cytosol, name, U) for name in ("postsynaptic_iqsec2", "iqsec2_cam", "iqsec2_ca4_cam")
)
parts: tuple[Component, ...] = (
    CalciumExchangeFactor(free=free, cam=repaired, inhibited=apo, loaded=loaded, ca=calcium,
                          quiet=mobile, signal=active, donor=gtp, released=gdp),
    Access(pool=free).named("postsynaptic_iqsec2_access"),
    synthesis(free, 0 * U / T, source="Optional postsynaptic supply."),
    degradation(free, 0.1 / T, source="Match IQSEC1 illustrative residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
