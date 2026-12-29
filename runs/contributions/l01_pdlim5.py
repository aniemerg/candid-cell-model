"""AMPK partitions alpha-PIX between edge PDLIM5 and beta-IPP.

Q96HC4 and doi:10.1038/ncomms7137, cultured cell Pdlim5 Ser177
phosphorylation displaces Arhgef6 and reduces peripheral Rac1 activity.
Extrapolate to human PDLIM5 and the shared alpha1 AMPK pool. Compare
edge RAC1 loading and parvin-mediated CDC42 activation at matched PIX
supply while changing AMPK. Count bound toward both PDLIM5 and PIX.
Only mobile PIX turns over in l01_parvb_pix. Treat scaffold as stable
during redistribution without converting hepatocyte hours into T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_parvb_pix import PixDock, pix, rac_gdp, rac, donor, displaced
from runs.contributions.l10_ampk import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EdgeExchange(Component):
    source = (
        "Borrow parvin docking and dilute RAC1 exchange with a 1 U "
        "half-scale. Restrict this edge output to Rac1. Assume equal "
        "1/T phosphorylation at unit substrates on free and occupied "
        "scaffolds, immediate PIX displacement and implicit phosphatase "
        "reset over 4 T. Assume a 2/T cap on scaffold transitions."
    )
    kinase: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    release = share(bound, capacity=ceiling * bound, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    block = cycle(rate=transfer * kinase * atp * scaffold,
                  per_cycle=[move(1, atp, adp), move(1, scaffold, marked)])
    eject = cycle(rate=transfer * kinase * atp * bound,
                  per_cycle=[move(1, atp, adp), move(1, bound, marked), form(1, mobile)])
    recover = cycle(rate=reset * marked,
                    per_cycle=[move(1, marked, scaffold), form(1, pi)])
    load = cycle(rate=exchange * bound * gtp * off / (half + off),
                 per_cycle=[move(1, off, on), move(1, gtp, gdp)], publish_extent=True)


edge, marked, bound = (cell.stock(cytosol, name, U) for name in
                       ("edge_pdlim5", "p177_pdlim5", "pdlim5_arhgef6"))
parts: tuple[Component, ...] = (
    PixDock(scaffold=edge, pix=pix, active=bound).named("pdlim5_pix"),
    EdgeExchange(kinase=active, scaffold=edge, marked=marked, bound=bound, mobile=pix,
                 atp=atp_c, adp=adp_c, pi=phosphate_c, off=rac_gdp, on=rac,
                 gtp=donor, gdp=displaced),
)
# Optional peripheral sites supplied by scenario.
start: dict[Stock, Quantity] = {edge: 0 * U, marked: 0 * U, bound: 0 * U}
