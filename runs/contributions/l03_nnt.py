"""Q13423 RHEA:47992. Follow one hydride per proton across the inner
membrane. Matrix NADPH production consumes one gradient equivalent.
The opposite direction replenishes NADH and drive. Matrix protons
are buffered as in l10_respiration. Count sites in assembled NNT.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Transhydrogenase(Component):
    source = (
        "Q13423. Assume rapid alternative substrate pair occupancy, "
        "unit pair weights at 1 U each and 1/T saturated turnover. "
        "Use gradient relative to 8 U (one ATP synthase rotation) as "
        "a bias favoring NADPH synthesis. No forward transfer "
        "without available drive. This proxy cannot infer membrane potential."
    )
    enzyme: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _forward = nadh * nadp * drive / (8 * U)
    _reverse = nad * nadph
    _scale = turnover * enzyme / (1 * U * U + _forward + _reverse)
    replenish = cycle(
        rate=_scale * _forward,
        per_cycle=[move(1, nadh, nad), move(1, nadp, nadph), spend(1, drive)],
        publish_extent=True,
    )
    pump = cycle(
        rate=_scale * _reverse,
        per_cycle=[move(1, nad, nadh), move(1, nadph, nadp), form(1, drive)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_nnt_sites", U)
route = Transhydrogenase(enzyme=active, nad=nad, nadh=nadh, nadp=nadp, nadph=nadph, drive=gradient)
# NNT forms a 2-chain enzyme. Mature NNT counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
nnt_assembly = homomer(
    "NNT", matrix, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q13423 (NNT), RHEA:47992, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(nnt_assembly.chain, 0.05 * U / T, source="Maintain one U active inner membrane sites."),
    degradation(active, 0.05 / T, source="Borrow SLC25A51 lifetime of 20 T."),
)
# Vary drive at fixed nucleotide totals. Net forward transfer increases
# NADPH for P5CS at the expense of NADH available to complex I.
start: dict[Stock, Quantity] = {active: 1 * U}
parts = (*parts, *nnt_assembly.parts)
start.update(nnt_assembly.start)
