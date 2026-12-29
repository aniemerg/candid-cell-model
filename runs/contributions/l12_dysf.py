"""R-HSA-5263628, PMIDs 19380584, 14506282 and 22421042.
Optional sarcolemmal maintenance pulse. Resolve calcium-dependent
annexin recruitment after dysferlin association. Assume exclusion
of other clients on occupied scaffold positions. Compare IRS1 tagging
and Cav3.2 recruitment at equal calcium input across annexin supply.

Each platform holds one caveolin position, one TRIM72 position and
one dysferlin. The capped state also holds one annexin. No oligomer
count inferred. Limit to redistribution before appreciable turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_cav3 import site
from runs.contributions.l09_trim72 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnnexinCapture(Component):
    source = (
        "Lump platform assembly at 1/T at unit partners. Borrow "
        "caveolin 1/(U T) capture and 2 T residence. Gate annexin "
        "capture at the shared 1 U calcium reference, assuming "
        "rapid calcium exchange and negligible buffering by annexin."
    )
    caveolin: Stock = reads_amount(U)
    trim: Stock = reads_amount(U)
    dysferlin: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    annexin: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=assembly * caveolin * trim * dysferlin,
                     per_cycle=[move(1, dysferlin, platform), spend(1, trim), spend(1, caveolin)])
    escape = cycle(rate=off * platform,
                   per_cycle=[move(1, platform, dysferlin), form(1, trim), form(1, caveolin)])
    bind = cycle(rate=on * annexin * platform * ca / (ca + 1 * U),
                 per_cycle=[move(1, platform, capped), spend(1, annexin)], publish_extent=True)
    release = cycle(rate=off * capped, per_cycle=[move(1, capped, platform), form(1, annexin)])


dysferlin, annexin, platform, capped = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("sarcolemmal_dysf", "mobile_anxa6", "cav3_trim72_dysf", "cav3_trim72_dysf_anxa6")
)
parts: tuple[Component, ...] = (
    Access(pool=platform).named("dysf_platform_access"),
    AnnexinCapture(caveolin=site, trim=active, dysferlin=dysferlin, platform=platform,
                   annexin=annexin, capped=capped, ca=calcium),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
