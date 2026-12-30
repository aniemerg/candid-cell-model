"""Competing extraction and exchange of the shared membrane RhoA pool.

Q8N392 row 538893 (IMP), PMID 21865595. Cell attachment experiments
link ARHGAP18 to reduced RhoA activity. Model an effective GAP route in
this context, without inferring exclusive specificity or direct binding.
Nature Cell Biol doi:10.1038/ncb0799_136 supports mDia1 activation by
Rho-GTP. Follow actin addition only. No stress fiber geometry or force.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.destinations import filament
from runs.contributions.l05_ggtase import membrane
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RhoSwitch(Component):
    source = (
        "Assume membrane clients from l05_ggtase carry GDP until exchange. "
        "Only GDP-bound RhoA can be extracted. Borrow 1/T exchange and "
        "GAP hazards at unit inputs from the CDC42 comparison, plus slow "
        "basal hydrolysis. Stable GEF activity over the pulse."
    )
    mobile: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    catalytic = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=limit * mobile, grant=proportional)
    activate = cycle(
        rate=exchange * gef * donor * mobile,
        per_cycle=[spend(1, mobile), spend(1, donor), form(1, signal), form(1, released)],
        publish_extent=True,
    )
    reset = cycle(
        rate=(basal + catalytic * gap) * signal,
        per_cycle=[spend(1, signal), form(1, mobile), form(1, pi)],
        publish_extent=True,
    )


class Dia1Growth(Component):
    source = (
        "Assume rapid reversible activation of a stable DIAPH1 dimer cohort "
        "with half response at 1 U RhoA-GTP. Ignore sequestration. Match "
        "l12_diaph2 maximal growth per dimer with implicit profilin and ATP."
    )
    signal: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    elongation = parameter(0.5 / (U * T), nonnegative=True)
    grow = flow(source=monomer, target=polymer,
                rate=elongation * dimers * monomer * signal / (half + signal), publish_total=True)


signal = cell.stock(cytosol, "membrane_rhoa_gtp", U)
gef = cell.stock(cytosol, "rhoa_active_gef", U)
gap = cell.stock(cytosol, "active_arhgap18", U)
dimers = cell.stock(cytosol, "diaph1_dimers", U)
switch = RhoSwitch(mobile=membrane, signal=signal, gef=gef, gap=gap,
                   donor=gtp, released=gdp, pi=phosphate_c)
growth = Dia1Growth(signal=signal, dimers=dimers, monomer=actb_protein, polymer=filament)
parts: tuple[Component, ...] = (
    switch, growth,
    synthesis(gap, 0.1 * U / T, source="Effective active supply balancing loss."),
    degradation(gap, 0.1 / T, source="Borrow l01_cdgap illustrative lifetime."),
)
# Provide GEF and membrane RhoA with free ACTB. Compare growth and phosphate
# release with varied GAP. Include signal in both RhoA and prenyl totals.
start: dict[Stock, Quantity] = {signal: 0 * U, gef: 0 * U, gap: 1 * U, dimers: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_arhgap18 = measured_lifetime("ARHGAP18", gap)
parts = life_arhgap18.renew(parts)
start.update(life_arhgap18.start)

parts = (*parts, *shared_draws(gef))
