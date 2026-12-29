"""Q9BQS7 RHEA:11148, PMID 22961397 human HEPH Fe(II) Km
4 micromolar at pH 5.0. For sensitivity only set local Fe scale
4 micromolar/U giving half response 1 U. Do not transfer the
acidic assay turnover to the basolateral surface. Match CP at
1 Fe/T for unit enzyme, Fe and oxygen. Buffer protons and water.
Conditional copper-loaded enterocyte HEPH, with apical DMT1
kept separate by omitting that pulse.

PMID 37277838 motivates transfer to transferrin. Use two equivalent
sites, one encounter/T per vacancy at unit ferric supply with
carbonate buffered. Existing CP and HEPHL1 products can enter too.
Compare ferroportin feedback and TFRC demand. Count one Fe on
monoferric cargo, two on holo and a single transferrin in each."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l05_cp import ferrous, ferric, oxygen
from runs.contributions.l01_tfr2 import apo, holo


class SurfaceIronTransfer(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(0.5 / (U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ferric, capacity=limit * ferric, grant=proportional)
    oxidize = cycle(rate=turnover * active * oxygen * ferrous / (half + ferrous),
                    per_cycle=[move(4, ferrous, ferric), spend(1, oxygen)], publish_extent=True)
    first = cycle(rate=2 * bind * apo * ferric,
                  per_cycle=[move(1, apo, mono), spend(1, ferric)])
    second = cycle(rate=bind * mono * ferric,
                   per_cycle=[move(1, mono, holo), spend(1, ferric)], publish_extent=True)


active = cell.stock(cytosol, "basolateral_copper_heph", U)
mono = cell.stock(cytosol, "monoferric_transferrin", U)
reaction = SurfaceIronTransfer(
    active=active,
    mono=mono,
    ferrous=ferrous,
    ferric=ferric,
    oxygen=oxygen,
    apo=apo,
    holo=holo,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    mono: 0 * U,
}
