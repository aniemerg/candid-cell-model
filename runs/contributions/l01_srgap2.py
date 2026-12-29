"""R-HSA-5665802. SRGAP2 capture of a Rac-activated FMNL1 end.

PMID 21148482 supports FH1 interaction, Rac GAP activity and suppression
of severing. Leave severing out. Select the Reactome cargo-bound state
and assume local turnover of the associated RAC1. Permit incorporation
during GAP occupancy, releasing SRGAP2 on that route. Compare FMNL1
growth and RAC1-GDP supply to KALRN with equal load and varying GAP.

Count occupied like l01_fmnl1.loaded plus one GAP. Hydrolysis returns
the terminal ACTB to filament and the incoming ACTB still on PFN2,
one end, a free dimer, GAP, GDP-loaded RAC1 and phosphate. Water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l01_fmnl1 as fm
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RacGapDock(TransContact):
    source = "Assume FH1 recruitment 1/(U T) and 2 T residence without catalysis."


class RacTermination(Component):
    source = (
        "Assume hydrolysis once per T per occupied GAP. Retain FMNL1 "
        "delivery at 1/T because a severing effect need not block addition."
    )
    held: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    profilin: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    add = parameter(1 / T, nonnegative=True)
    reset = cycle(rate=turnover * held, publish_extent=True,
                  per_cycle=[move(1, held, gdp), form(1, pi), form(1, gap), form(1, dimer),
                             form(1, end), form(1, polymer), form(1, cargo)])
    extend = cycle(rate=add * held, publish_extent=True,
                   per_cycle=[move(1, held, growing), form(1, polymer), form(1, profilin), form(1, gap)])


gap = cell.stock(cytosol, "available_srgap2", U)
held = cell.stock(cytosol, "srgap2_rac1_fmnl1_end_pfn2_actb", U)
parts: tuple[Component, ...] = (
    RacGapDock(receptor=gap, sites=fm.loaded, occupied=held),
    RacTermination(held=held, gap=gap, gdp=inactive, pi=phosphate_c, dimer=fm.dimer,
                   end=fm.ends.vacant, polymer=fm.ends.filament, cargo=fm.bound,
                   growing=fm.growing, profilin=fm.free),
    Access(pool=gap).named("srgap2_access"),
    Access(pool=held).named("srgap2_fmnl1_access"),
    synthesis(gap, 0 * U / T, source="Optional active SRGAP2 pulse."),
    degradation(gap, 0.05 / T, source="Assume free lifetime 20 T like FMNL1."),
)
start: dict[Stock, Quantity] = {gap: 0 * U, held: 0 * U}
