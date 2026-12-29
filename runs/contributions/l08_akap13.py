"""Q12802. PMID 11546812 and PMID 15229649 support G12-responsive
RhoA exchange and PKA-dependent Ser1565 recruitment of 14-3-3 beta.
Select a competent cortical AKAP-Lbc cohort during maintained G12
drive. Approximate local PKA exposure by shared active catalytic
alpha. Neither activation of G12 nor separate RII loading resolved.

Compare ROCK2-dependent NHE1 phosphorylation and DIAPH1 elongation
as cAMP changes at matched YWHAB. One ATP phosphate per marked
scaffold. Count all unoccupied and protected forms including retired
free scaffold. Bound retains one YWHAB unit. Each RhoA switch takes
one GTP for GDP. GAP activity remains in l02_arhgap18.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_arhgap18 as rho
from runs.contributions.l03_pkig import active, atp_c, adp_c
from runs.contributions.l04_brf1_ywhab import ywhab
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LbcControl(Component):
    source = (
        "Borrow l03_pkig 0.25/(U² T) PKA marking, l02_arhgap18 unit "
        "GEF rate and l08_sgk1 2 T residence with 1 T unit capture. "
        "Assume only YWHAB occupancy blocks exchange and turnover, "
        "no phosphate removal before the pulse ends."
    )
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * free * donor,
                 per_cycle=[move(1, free, marked), move(1, donor, spent)], publish_extent=True)
    block = cycle(rate=capture * marked * adaptor,
                  per_cycle=[move(1, marked, held), spend(1, adaptor)], publish_extent=True)
    release_site = cycle(rate=release * held, per_cycle=[move(1, held, marked), form(1, adaptor)])
    activate = cycle(rate=exchange * (free + marked) * resting * gtp,
                     per_cycle=[move(1, resting, ready), move(1, gtp, gdp)], publish_extent=True)


free, marked, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "cortical_akap_lbc", "akap_lbc_pser1565", "akap_lbc_pser1565_ywhab",
    )
)
parts: tuple[Component, ...] = (
    LbcControl(free=free, marked=marked, held=held, adaptor=ywhab, kinase=active,
               donor=atp_c, spent=adp_c, resting=rho.membrane, ready=rho.signal,
               gtp=rho.gtp, gdp=rho.gdp),
    synthesis(free, 0 * U / T, source="Optional G12-responsive scaffold supply."),
    Access(pool=free).named("akap_lbc_access"),
    Access(pool=marked).named("akap_lbc_marked_access"),
    *(degradation(s, 0.05 / T, source="Match MCF2L lifetime with no liver hours mapping.")
      for s in (free, marked)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
