"""Q96HP0 DOCK6. One DHR-2 site is shared by RAC1 and CDC42.

PMID 17196961 (Miyamoto 2007): Dock6 exchanges GDP for GTP on
both Rac1 and Cdc42 in vitro and in cells. Its expression rises
with differentiation of mouse N1E-115 cells, and knockdown lowers
activation of both GTPases and neurite outgrowth.

The recruited partner is the GDP-bound GTPase. Capture displaces
GDP and leaves one nucleotide-free RAC1 or CDC42 on one DOCK6
until GTP loads. A DOCK6 holding RAC1 cannot serve CDC42, and the
reverse, so a RAC1-GDP pulse lowers the DOCK6 left for CDC42
loading. When free GTP is short both intermediates persist and
hold the GEF. RAC1-GTP and CDC42-GTP then feed the existing
effector, GAP and Par routes. RhoGDI in l02_plxnb3 and CdGAP in
l01_cdgap act on the same pools.

Compare CDC42-GTP at equal DOCK6 and CDC42-GDP with and without a
RAC1-GDP pulse. Total RAC1 and CDC42 add their nucleotide-free
forms. Each completed exchange turns one free GTP into one free
GDP. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_armus import rac
from runs.contributions.l11_fgd5 import gdp as cdc42_off, gtp as cdc42_on
from runs.contributions.l12_kalrn import inactive as rac_off
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DualExchange(Component):
    source = (
        "PMID 17196961 for dual specificity. No relative rate was "
        "reported in the abstract, so assume equal handling. Borrow "
        "the l12_dock9 two-stage form with 2/(U T) capture and loading. "
        "Assume one GTPase per DHR-2 site, no GDP rebinding, and a "
        "held GEF protected from loss. The GEF is retained. Membrane "
        "access and upstream control of DOCK6 are absorbed in the "
        "free amount."
    )
    gef: Stock = reads_amount(U)
    rac_gdp: Stock = reads_amount(U)
    rac_held: Stock = reads_amount(U)
    rac_gtp: Stock = reads_amount(U)
    cdc_gdp: Stock = reads_amount(U)
    cdc_held: Stock = reads_amount(U)
    cdc_gtp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(2 / (U * T), nonnegative=True)
    take_rac = cycle(rate=capture * gef * rac_gdp,
                     per_cycle=[move(1, rac_gdp, rac_held), spend(1, gef), form(1, released)])
    load_rac = cycle(rate=loading * rac_held * donor,
                     per_cycle=[move(1, rac_held, rac_gtp), spend(1, donor), form(1, gef)],
                     publish_extent=True)
    take_cdc = cycle(rate=capture * gef * cdc_gdp,
                     per_cycle=[move(1, cdc_gdp, cdc_held), spend(1, gef), form(1, released)])
    load_cdc = cycle(rate=loading * cdc_held * donor,
                     per_cycle=[move(1, cdc_held, cdc_gtp), spend(1, donor), form(1, gef)],
                     publish_extent=True)


free = cell.stock(cytosol, "free_dock6", U)
rac_held = cell.stock(cytosol, "dock6_nucleotide_free_rac1", U)
cdc_held = cell.stock(cytosol, "dock6_nucleotide_free_cdc42", U)
parts: tuple[Component, ...] = (
    DualExchange(gef=free, rac_gdp=rac_off, rac_held=rac_held, rac_gtp=rac,
                 cdc_gdp=cdc42_off, cdc_held=cdc_held, cdc_gtp=cdc42_on,
                 donor=gtp, released=gdp).named("l08_dock6_dual_exchange"),
    Access(pool=free).named("l08_dock6_access"),
    # No DOCK6 translation is modeled. Expression rose with neuronal
    # differentiation in the cited work, so the cohort is an input.
    synthesis(free, 0 * U / T, source="Optional DOCK6 cohort. Zero is a default, not a measurement."),
    degradation(free, 0.1 / T, source="Borrow the 10 T free lifetime used for DOCK4 and DOCK9."),
)
start: dict[Stock, Quantity] = {free: 0 * U, rac_held: 0 * U, cdc_held: 0 * U}
