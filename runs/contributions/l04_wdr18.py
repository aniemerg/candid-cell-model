"""Human structure doi:10.1038/s41467-022-34610-0 supports two
PELP1 and two WDR18 per scaffold. doi:10.1038/s41467-025-58732-3
also resolves a single TEX10 class as used downstream. PMC3061037
links these factors to 32S processing in human cells. Assume sequential
pairing and tetramerization, with other accessories permissive.

At matched LAS1L and TEX10 input vary nucleolar WDR18 and follow
XRN2 substrate. Include two of each subunit from incomplete scaffold
onward. Supply only the free constituents of any additional scaffold.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_las1l import Access, incomplete
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus


class RixScaffold(Component):
    source = "Borrow LAS1L dimerization 0.5/(U T) and assume stable scaffolds."
    pair: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * pair * pair,
                     per_cycle=[spend(2, pair), form(1, scaffold)], publish_extent=True)


pelp1, wdr18, pair = (
    cell.stock(nucleus, name, U) for name in ("nucleolar_pelp1", "free_wdr18", "pelp1_wdr18")
)
parts: tuple[Component, ...] = (
    CapPartner(cap=pelp1, partner=wdr18, occupied=pair).named("pelp1_wdr18_binding"),
    Access(pool=pair).named("pelp1_wdr18_access"),
    RixScaffold(pair=pair, scaffold=incomplete),
)
start: dict[Stock, Quantity] = {pelp1: 0 * U, wdr18: 0 * U, pair: 0 * U}
