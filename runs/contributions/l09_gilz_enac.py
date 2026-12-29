"""R-HSA-2682349. PMID 19380724 reports RAF1 and NEDD4L
inhibition by GILZ1 and SGK1 in an epithelial channel complex.
Resolve RAF1-associated ligase alongside l11_sgk3 retrieval by
unbound NEDD4L. Assume access of S259-cleared RAF1. Compare
sodium influx and HERC1 access at matched GILZ1 with varied SGK1.
Count both complexes in RAF1 and NEDD4L, only protected in GILZ1
and SGK1. One internal channel holds alpha, beta and gamma and a
tag set (multiubiquitination PMID 17381423).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_shoc2 import raf1
from runs.contributions.l08_sgk1 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_sgk3 import ligase, channel, internal, donor
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RafLigase(InhibitorBinding):
    source = (
        "One effective site per partner, without requiring direct "
        "binding. Assume 1/(U T) association and 0.5/T release."
    )


class GilzBlock(Component):
    source = (
        "Test complete reversible exclusion of channel tagging while "
        "both regulators occupy the complex. No additional covalent "
        "modification assigned here. Match 1 T unit encounter and 2 T "
        "residence. Borrow l11_sgk3 retrieval at 1/(U² T), one donor "
        "package per channel, retaining the RAF1-NEDD4L pair."
    )
    pair: Stock = reads_amount(U)
    gilz: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    protect = cycle(rate=binding * pair * gilz * kinase,
                    per_cycle=[move(1, pair, held), spend(1, gilz), spend(1, kinase)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, pair), form(1, gilz), form(1, kinase)])
    tag = cycle(rate=transfer * surface * package * pair,
                per_cycle=[move(1, surface, internal), spend(1, package)], publish_extent=True)


gilz, pair, protected = states = tuple(cell.stock(cytosol, name, U) for name in (
    "epithelial_gilz1", "enac_raf1_nedd4l", "enac_raf1_nedd4l_gilz1_sgk1",
))
parts: tuple[Component, ...] = (
    RafLigase(inhibitor=raf1, partner=ligase, bound=pair),
    GilzBlock(pair=pair, gilz=gilz, kinase=active, held=protected, surface=channel,
              package=donor, internal=internal),
    Access(pool=active).named("epithelial_sgk1_access"),
    Access(pool=gilz).named("gilz1_access"),
    Access(pool=pair).named("raf1_nedd4l_access"),
    synthesis(gilz, 0 * U / T, source="Optional GILZ1 delivery."),
    degradation(gilz, 0.1 / T, source="Borrow SGK1 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
