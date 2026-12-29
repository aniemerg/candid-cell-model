"""Optional lipoprotein secretion in a compatible intestinal cell.

Vary SAR1B hydrolysis at equal assembled apoB48 particle pulse and compare
COPII availability and extracellular particles before APOBR uptake.
Loaded contains one GTP-SAR1B, one SURF4 site, one coat equivalent and
one particle. Follow one bound nucleotide per SAR1B including incoming
GDP-loaded protein and the bound GDP leaving with retired protein.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_apobr import outside
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import free, SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LipoproteinExit(Component):
    source = (
        "Q9Y6B6 RHEA:19669. PMID 36369712 human SAR1B GTP hydrolysis "
        "at 37 C, reported 40.8 nmol/h/mg, a mass-specific assay rate. "
        "Do not equate this with coat-stimulated turnover. PMID 32358066 "
        "and 33186557 support lipoprotein export. Assume mature apoB48 "
        "particle input, stable SURF4 with rapid return and one effective "
        "GTP per coat slot. Fold SEC23 stimulation into COPII 1.6/T "
        "release and use 0.9/T unit loading and 0.8/T transit. Choose "
        "unit exchange in 1 T with twice this access ceiling."
    )
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    outbound: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(0.9 / (U * U * U * T), nonnegative=True)
    hydrolysis = parameter(1.6 / T, nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(resting, capacity=ceiling * resting, grant=proportional)
    exchange = cycle(rate=activation * gef * resting * gtp,
                     per_cycle=[move(1, resting, active), move(1, gtp, gdp)])
    package = cycle(rate=capture * active * site * particle * coat,
                    per_cycle=[move(1, particle, loaded), spend(1, active),
                               spend(1, site), spend(1, coat)])
    release = cycle(rate=hydrolysis * loaded,
                    per_cycle=[move(1, loaded, outbound), form(1, resting), form(1, pi),
                               form(1, site), form(1, coat)], publish_extent=True)
    transfer = flow(source=outbound, target=golgi, rate=transit * outbound)


gef = cell.stock(cytosol, "er_active_sec12", U)
resting = cell.stock(cytosol, "sar1b_gdp", U)
active = cell.stock(cytosol, "er_sar1b_gtp", U)
site = cell.stock(cytosol, "available_surf4", U)
particle, loaded, outbound, golgi = (
    cell.stock(cytosol, "apob48_particle_" + state, U)
    for state in ("er", "surf4_sar1b_copii", "outbound", "golgi")
)
route = LipoproteinExit(gef=gef, resting=resting, active=active, gtp=gtp, gdp=gdp,
                        pi=phosphate_c, site=site, particle=particle, coat=free,
                        loaded=loaded, outbound=outbound, golgi=golgi)
delivery = SurfaceDelivery(arrived=golgi, exposed=outside).named("apob48_secretion")
parts: tuple[Component, ...] = (
    route, delivery,
    synthesis(gef, 0.1 * U / T, source="Assume steady unit SEC12."),
    synthesis(resting, 0 * U / T, source="Add GDP-SAR1B together with the optional particle pulse."),
    *(degradation(s, 0.1 / T, source="Assume 10 T lifetime for free enzyme.") for s in (gef, resting)),
)
start: dict[Stock, Quantity] = {
    gef: 1 * U, resting: 0 * U, active: 0 * U, site: 1 * U,
    particle: 0 * U, loaded: 0 * U, outbound: 0 * U, golgi: 0 * U,
}
