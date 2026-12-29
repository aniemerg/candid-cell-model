"""P52566, PMID 7512369. PMID 19321744 supports Src phosphorylation
and lower RAC1 association in human-cell and biochemical assays.
Use the accessible adhesion Src cohort for a local response. Resolve
only GDP-loaded RAC1. No claim of direct Src-driven nucleotide exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_kalrn import inactive
from runs.contributions.l12_met_pxn import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaExtraction(Component):
    source = (
        "Assume one GDI-beta per membrane-available RAC1-GDP. Borrow "
        "l02_plxnb3 unit encounter and 2 T residence. Represent reduced "
        "occupancy as phosphorylation-coupled release with no rebinding "
        "during the pulse. Assume one effective Tyr153 transfer per T "
        "at unit kinase and ATP. GDP stays on RAC1 throughout."
    )
    gdi: Stock = reads_amount(U)
    rac: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    extract = cycle(rate=binding * gdi * rac,
                    per_cycle=[move(1, rac, held), spend(1, gdi)])
    return_rac = cycle(rate=off * held,
                       per_cycle=[move(1, held, rac), form(1, gdi)])
    release = cycle(rate=transfer * kinase * held * atp,
                    per_cycle=[move(1, held, rac), form(1, marked), move(1, atp, adp)],
                    publish_extent=True)


gdi = cell.stock(cytosol, "available_rhogdi_beta", U)
held = cell.stock(cytosol, "rhogdi_beta_rac1_gdp", U)
marked = cell.stock(cytosol, "membrane_rhogdi_beta_py153", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("rhogdi_beta_rac1_access"),
    BetaExtraction(gdi=gdi, rac=inactive, held=held, kinase=enzyme, marked=marked,
                   atp=atp_c, adp=adp_c),
)
# At equal RAC1 compare PLEKHG3 exchange with varying adhesion Src.
# Held retains both partners and GDP. Marked holds the ATP phosphate.
start: dict[Stock, Quantity] = {gdi: 0 * U, held: 0 * U, marked: 0 * U}
