"""Compare K and Ca influx and pump ATP use for a finite TMC1 cohort.
Use the TMC2 endolymph convention, varying sustained mechanical drive.
Track open plus shut channels and both sides of each ion transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import potassium_in, potassium_out, phosphate_c
from runs.contributions.l10_pmca3 import SurfaceCalciumPump
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TmcOneOpening(Component):
    source = (
        "Q8TDI8 RHEA:29671. PMID 23871232 mouse hair cell recordings "
        "motivate independent cation fluxes. Assume mature complexes "
        "with intact tip links, 1/T closing as for TMC2 and optional "
        "opening hazard representing bundle deflection. Borrow TMC2 K "
        "scale and assume half its Ca coefficient to explore lower Ca "
        "permeability under fixed inward drive. No voltage prediction."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    drive = parameter(0 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    k_rate = parameter(1 / (U * T), nonnegative=True)
    ca_rate = parameter(0.5 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(closed, capacity=ceiling * closed, grant=proportional)
    open_channel = flow(source=closed, target=opened, rate=drive * closed)
    close = flow(source=opened, target=closed, rate=closure * opened)
    potassium = flow(source=ko, target=ki, rate=k_rate * opened * ko, publish_total=True)
    calcium = flow(source=co, target=ci, rate=ca_rate * opened * co, publish_total=True)


closed = cell.stock(cytosol, "closed_bundle_tmc1_channels", U)
opened = cell.stock(cytosol, "open_bundle_tmc1_channels", U)
pump = cell.stock(cytosol, "apical_pmca2", U)
# PMID 15357414 mouse stereocilia PMCA2 and endolymph Ca. Borrow PMCA3
# kinetics and 1 Ca/ATP with protons buffered and common cytosolic Ca.
parts: tuple[Component, ...] = (
    TmcOneOpening(closed=closed, opened=opened, ko=potassium_out, ki=potassium_in, co=bath, ci=calcium),
    SurfaceCalciumPump(active=pump, inside=calcium, outside=bath, atp=atp_c,
                       adp=adp_c, phosphate=phosphate_c).named("apical_pmca2"),
    *(part for stock in (closed, pump) for part in (
        synthesis(stock, 0 * U / T, source="Optional mature hair bundle pulse."),
        degradation(stock, 0.1 / T, source="Borrow PMCA3 lifetime, open channels protected."),
    )),
)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U, pump: 0 * U}
