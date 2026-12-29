"""R-HSA-975814. Finite occupancy through two successive cleavages.

PMC2474516 fly GMII structural work suggests a common site.
Assume the four-mannose intermediate remains bound until the
second cleavage. Apply the same topology conditionally to human
MAN2A2 (P49641 by similarity). Niu PMID 35579278 hepatocyte total
339000 MAN2A1 copies and Mathieson PMID 29449567 gene half-lives
42.771 and 40.934 h lack mature fraction and U,T conversion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.protein_turnover import degradation, synthesis


class MedialMannosidase(Component):
    source = (
        "Assume two equal 0.5 T stages per occupied enzyme, dilute "
        "capture at 2/(U T), and allocation of two free pools per T. "
        "Only free enzyme subject to loss."
    )
    enzyme: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    mannose: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    first = cycle(rate=capture * enzyme * five,
                  per_cycle=[move(1, five, four), spend(1, enzyme), form(1, mannose)], publish_extent=True)
    second = cycle(rate=turnover * four,
                   per_cycle=[move(1, four, three), form(1, enzyme), form(1, mannose)], publish_extent=True)


class MedialAccess(Component):
    source = "Allow two glycan pools per T across competing isoenzymes."
    glycan: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(glycan, capacity=limit * glycan, grant=proportional)


alternate = golgi_stock("active_man2a2")
bound = golgi_stock("man2a1_glcnac_man4_glcnac2")
other = golgi_stock("man2a2_glcnac_man4_glcnac2")
parts: tuple[Component, ...] = (
    synthesis(alternate, 0 * U / T, source="Optional mature MAN2A2 input."),
    degradation(alternate, 0.05 / T, source="Borrow free MAN2A1 20 T lifetime."),
)
# Compare MGAT2 supply with and without alternate at equal five.
# Both intermediates count once in mannose release and enzyme totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in (alternate, bound, other)}
