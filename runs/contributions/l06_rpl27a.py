"""Resolve the large-subunit branch of the existing Pol I precursor cohort.

Compare an RPL27A message pulse with nuclear arrival on or off. Translation
itself draws on the shared ribosomes in both runs. Count each released
large rRNA set in remainder, particle, spare or cumulative supply.reserve.
The latter already transfers matched capacity to l05_readiness.waiting.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions import l05_processome as ss, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class LargeAssembly(Component):
    source = (
        "R03 P46776 row 275425 (HDA, cytosolic large subunit). PMC5216985 "
        "human cell subunit profiles show reduced 60S after RPL27A depletion. "
        "Model a requirement for one uL15 per new particle, without assigning "
        "a precise rRNA processing stage. Pool import and nucleolar targeting. "
        "Assume sufficient 5S, other proteins, export receptors and late "
        "maturation factors. Only free cytosolic protein retires here."
    )
    protein: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    rrna: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    sharing = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1.5 / T, nonnegative=True)
    incorporation = parameter(2 / (U * T), nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=nuclear, rate=transit * protein)
    assemble = cycle(
        rate=incorporation * nuclear * rrna,
        per_cycle=[spend(1, nuclear), spend(1, rrna), form(1, particle)],
        publish_extent=True,
    )
    finish = flow(source=particle, target=spare, rate=maturation * particle, publish_total=True)


message = cell.stock(cytosol, "rpl27a_mrna", U)
engaged = cell.stock(cytosol, "rpl27a_ribosomes", U)
protein = cell.stock(cytosol, "rpl27a", U)
nuclear = cell.stock(nucleus, "rpl27a", U)
particle = cell.stock(nucleus, "ul15_pre_60s", U)
translate = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=protein,
).named("translate_rpl27a")
loss = degradation(protein, 0.2 / T, source="Unimported uL15 loss slower than illustrative import.")
assembly = LargeAssembly(
    protein=protein, nuclear=nuclear, rrna=ss.remainder, particle=particle, spare=ss.spare,
)
parts: tuple[Component, ...] = (translate, loss, assembly)
# Stable template pulse only when supplied. Rates chosen to resolve sequential
# delays on the same T scale as small-subunit processing, all synthetic.
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, protein: 0 * U, nuclear: 0 * U, particle: 0 * U,
}
