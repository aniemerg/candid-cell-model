"""One lysosomal spermine pulse competes with MAOA for oxygen after export.

Q9NQ11, PMID 31996848, RHEA:63368. Use the 76 µM apparent spermine
Km as an occupancy proxy at an assumed lumenal 1 mM/U, borrowing
the scale of l08_vpat. No transfer of the 159 nmol/min/mg ATPase
specific activity to net cargo flux. Count one ATP equivalent per
exported spermine. Buffer protons and water. Ignore other polyamines.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_putrescine import spermidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SpermineRecovery(Component):
    source = (
        "Assume maximum transport of 1 U/T at unit ATP and active carrier. "
        "Human SMOX Q9NWM0 EC 1.5.3.16. Assume FAD-loaded oxidase, "
        "buffered water and low-load oxidation on the MAOA encounter scale. "
        "Keep three-carbon aldehyde separate from the recovered polyamine."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    half = parameter(0.076 * U)
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    export = cycle(rate=activity * carrier * atp * lumen / (half + lumen),
                   per_cycle=[move(1, lumen, substrate), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)
    convert = cycle(
        rate=oxidation * oxidase * substrate * oxygen,
        per_cycle=[move(1, substrate, product), spend(1, oxygen), form(1, aldehyde), form(1, peroxide)],
        publish_extent=True,
    )


active = cell.stock(lysosome, "active_atp13a2", U)
lumen = cell.stock(lysosome, "spermine", U)
spermine = cell.stock(cytosol, "spermine", U)
smox = cell.stock(cytosol, "active_smox", U)
aldehyde = cell.stock(cytosol, "3_aminopropanal", U)
route = SpermineRecovery(
    carrier=active, lumen=lumen, substrate=spermine, atp=atp_c, adp=adp_c, pi=phosphate_c,
    oxidase=smox, oxygen=oxygen, product=spermidine, aldehyde=aldehyde, peroxide=cytosolic,
)
parts: tuple[Component, ...] = (
    route,
    *(rule for enzyme in (active, smox) for rule in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady active delivery at unit stock."),
        degradation(enzyme, 0.1 / T, source="Borrow ZnT illustrative 10 T lifetime."),
    )),
)
# Vary lumenal input and compare VPAT loading. Each recovered spermidine
# produces one aldehyde, independent of subsequent peroxide consumption.
start: dict[Stock, Quantity] = {
    active: 1 * U, smox: 1 * U, lumen: 0 * U, spermine: 0 * U, aldehyde: 0 * U,
}
