"""Human-GEM MAR04614 resolved through diphosphates. Human RR
PMID 27634056 supports dTTP selection for GDP. Reuse assembled
cytosolic activity equivalents and the l02_rrm1 dATP-off state.
Reduce GDP from the GTPase cycle, then l10_ndpk_dg or pyruvate
kinase can supply dGTP. No direct GTP reduction or matrix TXN2.

At matched GDP and total RNR vary dTTP and compare dADP output,
pyruvate kinase demand and TXNRD1 oxidation of NADPH. Count one
TXN dithiol to disulfide per dGDP and one guanine throughout.
Switching conserves total sites over ADP, pyrimidine, GDP and
inhibited cohorts. Only l05_txnrd1 supplies new complexes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_dctd import dttp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l10_pyruvate import dgdp, dgtp
from runs.contributions.l10_rnr_udp import rnr, reduced, oxidized, datp, inactive, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class GuanineSelection(Component):
    source = (
        "Borrow l10_rnr_udp 1 U nondepleting effector scales and "
        "1/T switching. Route exchange through the ADP state, with "
        "dGTP and ATP favoring return. Use the ADP dilute chemistry "
        "and dATP inhibition rates. Buffer water."
    )
    adp_sites: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    dttp: Stock = reads_amount(U)
    dgtp: Stock = reads_amount(U)
    datp: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    switch = parameter(1 / T, nonnegative=True)
    inhibit = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _selection = switch / (1 * U + atp + dgtp + dttp)
    select = flow(source=adp_sites, target=sites, rate=_selection * adp_sites * dttp)
    reset = flow(source=sites, target=adp_sites, rate=_selection * sites * (1 * U + atp + dgtp))
    suppress = flow(source=sites, target=off, rate=inhibit * sites * datp)
    reduce = cycle(rate=activity * sites * substrate * dithiol,
                   per_cycle=[move(1, substrate, product), move(1, dithiol, disulfide)], publish_extent=True)


sites = cell.stock(cytosol, "gdp_selective_rnr", U)
parts: tuple[Component, ...] = (
    GuanineSelection(adp_sites=rnr, sites=sites, off=inactive, atp=atp_c, dttp=dttp, dgtp=dgtp,
                     datp=datp, substrate=gdp, product=dgdp, dithiol=reduced, disulfide=oxidized),
    Access(pool=sites).named("gdp_selective_rnr_access"),
    degradation(sites, 0.1 / T, source="Match ADP and pyrimidine selective 10 T residence."),
)
start: dict[Stock, Quantity] = {sites: 0 * U}
