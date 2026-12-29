"""Q9NXH3. In an optional intestinal cohort start with GBPI-1
already phosphorylated by PKC. Compare PPP1CA recruitment by
SHOC2 at fixed NRAS-GTP and different active PKA. Count one GBPI
and one phosphatase in the complex. The PKA product retains the
initial mark and one additional phosphate from ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pkig import active
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GbpiBlock(EffectorBinding):
    source = (
        "PMID 12974676 PKC-phosphorylated recombinant GBPI-1 inhibits "
        "PP1, IC50 3 nM. Assume tight binding to free PPP1CA with "
        "2/(U T) capture and 0.2/T release. Illustrative 0.1 U "
        "midpoint, not a conversion of IC50 to Kd."
    )


class GbpiSilencing(Component):
    source = (
        "PMID 12974676 further phosphorylation by PKA suppresses "
        "inhibition. Resolve one effective transfer to free inhibitor "
        "at unit-input 1/T. No site assignment, no dephosphorylation "
        "or replacement of the supplied cohort during this pulse."
    )
    pka: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * pka * inhibitor * atp,
                 per_cycle=[move(1, inhibitor, silent), move(1, atp, adp)], publish_extent=True)


inhibitor, held, silent = states = tuple(cell.stock(cytosol, name, U) for name in (
    "gbpi1_pkc_mark", "gbpi1_pkc_ppp1ca", "gbpi1_pkc_pka_marks",
))
parts: tuple[Component, ...] = (
    GbpiBlock(site=ppp1ca, free=inhibitor, bound=held, capture=2 / (U * T), escape=0.2 / T),
    GbpiSilencing(pka=active, inhibitor=inhibitor, silent=silent, atp=atp_c, adp=adp_c),
    Access(pool=inhibitor).named("gbpi_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
