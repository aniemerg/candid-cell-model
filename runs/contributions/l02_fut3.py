"""R-HSA-5693925 and NBK579929, type 1 epithelial Lewis determinants.

Select GlcNAc ends extended by B3GALT1. FUT3 adds alpha1,4 fucose
to GlcNAc. FUT2 can first add alpha1,2 fucose to terminal Gal,
giving type 1 H and then Lewis b via FUT3. Count distinct termini,
without pooling type 2 LacNAc or assigning FUT3 to a specific tissue.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_b3galt1 import type1
from runs.contributions.l02_fut6 import GolgiFucoseAccess, LewisXTransfer
from runs.contributions.l02_fut8 import gdp, lumen
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.protein_turnover import degradation, synthesis


class TypeOneFucosylation(Component):
    source = (
        "Use equal unit midpoints for type 1 and H at FUT3 as a "
        "comparison baseline. Share turnover across acceptors. Dilute "
        "donor scale matches FUT6 at low acceptor. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    h: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _capacity = activity * enzyme * donor / (half + initial + h)
    simple = cycle(rate=_capacity * initial,
                   per_cycle=[move(1, initial, a), move(1, donor, released)], publish_extent=True)
    double = cycle(rate=_capacity * h,
                   per_cycle=[move(1, h, b), move(1, donor, released)], publish_extent=True)


class TypeOneH(LewisXTransfer):
    source = "Assume FUT2 dilute transfer scale as for FUT6. First addition to Gal only."


fut2, fut3, h, a, b = states = tuple(golgi_stock(name) for name in (
    "active_fut2", "active_fut3", "type1_h", "lewis_a", "lewis_b",
))
parts: tuple[Component, ...] = (
    GolgiFucoseAccess(sugar=type1).named("type1_terminal_access"),
    TypeOneH(active=fut2, site=type1, product=h, donor=lumen, released=gdp),
    TypeOneFucosylation(enzyme=fut3, donor=lumen, released=gdp, initial=type1, h=h, a=a, b=b),
    *(part for enzyme in (fut2, fut3) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional epithelial enzyme pulse."),
        degradation(enzyme, 0.05 / T, source="Assume FUT6 lifetime."),
    )),
)
# Compare FUT8 transfer and Lewis a at fixed FUT3 with and without
# FUT2. H + a + 2 b counts GDP-fucose used from unmodified input.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
