"""Resolve a RIOK2-dependent fraction of pre-40S processing.

For an exclusively resolved comparison set l05_processome.supply.transit
to zero in both arms and provide spare 60S. Vary release at equal factor
supply. Follow supply.reserve, l05_readiness recovery and translation starts.
The default lumped path represents other particles with implicit factors,
so removal of this added cohort is not a whole-cell knockout.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions import l05_processome as ss, l10_exchange as energy
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RioExport(Component):
    source = (
        "Q9BVS4 rows 656446-47 (IMP), 656454 (IDA), PMID 19564402. "
        "One assembly factor accompanies a pre-40S particle from nuclear "
        "capture through export. Export partners implicit. Proportional "
        "allocation between resolved and lumped particles, and between "
        "factor capture and turnover."
    )
    factor: Stock = reads_amount(U)
    # P60866, PMID 23636399, human 40S structural uS10. Yeast pre-40S
    # (doi:10.1038/s41467-019-10678-z) supports coupling to Rio2.
    # Lump one nuclear incorporation with direct loading, without
    # imposing an order. The SLX9 cohort arrives with implicit uS10.
    # Each loaded particle retains one copy through translation.
    us10: Stock = reads_amount(U)
    incorporation = parameter(5 / U, nonnegative=True)
    precursor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    competition = share(us10, capacity=ceiling * us10, grant=proportional)
    allocation = share(precursor, capacity=ceiling * precursor, grant=proportional)
    reuse = share(factor, capacity=ceiling * factor, grant=proportional)
    association = parameter(2 / (U * T), nonnegative=True)
    transit = parameter(2 / T, nonnegative=True)
    load = cycle(
        rate=association * factor * precursor * incorporation * us10,
        per_cycle=[spend(1, us10), spend(1, factor), spend(1, precursor), form(1, loaded)],
        publish_extent=True,
    )
    export = flow(source=loaded, target=exported, rate=transit * loaded)


class RioRelease(Component):
    source = (
        "PMID 34125833, human cells. Delayed RIOK2 dissociation impairs "
        "maturation despite maintained protein levels. Resolve recycling "
        "separately from production. Assume one ATP hydrolysis per released "
        "particle, with late cleavage pooled. The "
        "release constant describes the basal unprimed cohort."
    )
    exported: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    release = parameter(2 / (U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    finish = cycle(
        rate=release * exported * atp,
        per_cycle=[spend(1, exported), spend(1, atp), form(1, adp), form(1, pi), form(1, mature), form(1, cyt)],
        publish_extent=True,
    )
    recycle = flow(source=cyt, target=factor, rate=recycling * cyt)


factor = cell.stock(nucleus, "available_riok2", U)
loaded = cell.stock(nucleus, "riok2_pre40s", U)
exported = cell.stock(cytosol, "riok2_pre40s", U)
cyt = cell.stock(cytosol, "recycling_riok2", U)
# Match the old direct entry rate at 0.2 U, the initial RIOK2 scale.
# No T-to-hour map for the total hepatocyte RPS20 half-life (PMID 29449567).
us10 = cell.stock(nucleus, "free_rps20", U)
us10_in = synthesis(us10, 0.01 * U / T, source="Assume RIOK2-scale delivery including import.")
us10_out = degradation(us10, 0.05 / T, source="Borrow free RIOK2 loss for unassembled uS10.")
entry = RioExport(us10=us10, factor=factor, precursor=ss.immature, loaded=loaded, exported=exported)
exit_step = RioRelease(exported=exported, mature=ss.mature, cyt=cyt, factor=factor,
                       atp=energy.atp_c, adp=energy.adp_c, pi=phosphate_c)
supply = synthesis(factor, 0.01 * U / T, source="Effective production and nuclear import.")
loss = degradation(factor, 0.05 / T, source="Slow turnover of unoccupied nuclear factor.")
parts: tuple[Component, ...] = (entry, exit_step, supply, loss, us10_in, us10_out)
# Synthetic factor pool near processome abundance and per-step delays
# comparable with its remodeling time. Factor balance includes both complexes.
start: dict[Stock, Quantity] = {
    us10: 0.2 * U, factor: 0.2 * U, loaded: 0 * U, exported: 0 * U, cyt: 0 * U,
}
