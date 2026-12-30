"""Resolve late maturation of a fraction of eL31/uL15 particles.

Human cells, PMID 33048000: nucleoplasmic DDX55 contacts helix H62 of
28S domain IV and supports large subunit rRNA maturation. Represent
this window within the GTPBP4-bound pool. Order relative to GTPBP4
release is assumed, with no direct DDX55:GTPBP4 interaction required.
One path keeps its lumped maturation. Each particle taking this route
instead uses DDX55, then the same GTPBP4 hydrolysis on NMD3 export
and finally the existing LSG1 release. No direct spare 60S credit here.
Count remodeled particles in GTPBP4, eL31, uL15 and large RNA balances.
NMD3 cycles between nuclear, exported, LSG1-held and released states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l06_gtpbp4 as late, l08_lsg1 as release
from runs.contributions import l10_exchange as energy, l10_cyclase as donor, l10_nak as ions
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class LargeSubunitExport(Component):
    source = (
        "Q8NHQ9 RHEA:13065. One ATP minimum per remodeling. Assume "
        "1 T at 0.25 U DDX55 and unit ATP as for GNL3L, 1 T export "
        "at unit GTP and NMD3, 1 T NMD3 return with import work implicit."
    )
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    gtpase: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(5 / T, nonnegative=True)
    activity = parameter(4 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    reentry = parameter(1 / T, nonnegative=True)
    access = share(particle, capacity=ceiling * particle, grant=proportional)
    remodel = cycle(
        rate=activity * enzyme * particle * atp,
        per_cycle=[move(1, particle, ready), move(1, atp, adp), form(1, phosphate)],
        publish_extent=True,
    )
    export = cycle(
        rate=transit * ready * adapter * gtp,
        per_cycle=[spend(1, ready), spend(1, adapter), form(1, gtpase), form(1, exported),
                   move(1, gtp, gdp), form(1, phosphate)], publish_extent=True,
    )
    recycle = flow(source=released, target=adapter, rate=reentry * released)


active = cell.stock(nucleus, "active_ddx55", U)
ready = cell.stock(nucleus, "ddx55_remodeled_gtpbp4_pre60s", U)
adapter = cell.stock(nucleus, "available_nmd3", U)
# DDX55 (UniProt Q8NHQ9, RHEA:13065) supplies the nucleus pool read by LargeSubunitExport.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "DDX55", active, 0.025 * U / T,
    source='Assume GNL3L-like nucleoplasmic delivery.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    LargeSubunitExport(enzyme=active, particle=late.bound, ready=ready, gtpase=late.active,
                       adapter=adapter, exported=release.particle, released=release.adapter,
                       atp=energy.atp_c, adp=energy.adp_c, gtp=donor.gtp, gdp=donor.gdp,
                       phosphate=ions.phosphate_c),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow GNL3L lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, ready: 0 * U, adapter: 1 * U}
start.update(expression_birth.start)
