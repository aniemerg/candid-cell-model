"""Optional neuronal lysosomal glucose pulse.

Provide one U lumenal glucose and compare carrier activity. Follow
l10_agl.kinase glucose phosphorylation and l08_zinc.recovery ATP use.
Every exported hexose draws on the same lysosomal acid supply as zinc
exchange. This is net release before gradient reversal. Exchangeable
proton amounts stand in for available drive, without a pH calculation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l08_zinc import lysosome, acid, displaced
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LysosomalHexoseExport(Component):
    source = (
        "R03 Q9Y2W3 rows 772419 (IMP), 772421 (IDA), 772426 (IMP). "
        "PMC11507716 Fig 4E-F, endogenous human iNeuron localization "
        "supports a lysosomal route. Treat the supplied hexose as glucose "
        "and hypothesize one proton per sugar. No coupling ratio inferred "
        "from localization. At initial 2 U acid and 1 U carrier, borrow "
        "the 1/T exchange timescale of the shared zinc carrier."
    )
    transporter: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    export = cycle(
        rate=activity * transporter * lumen * acid,
        per_cycle=[move(1, lumen, cyt), move(1, acid, displaced)],
        publish_extent=True,
    )


carrier = cell.stock(lysosome, "active_slc45a1", U)
lumen = cell.stock(lysosome, "glucose", U)
transport = LysosomalHexoseExport(
    transporter=carrier, lumen=lumen, cyt=glucose, acid=acid, displaced=displaced,
)
supply = synthesis(carrier, 0.1 * U / T, source="Assume delivery balancing loss at 1 U.")
loss = degradation(carrier, 0.1 / T, source="Assume 10 T lifetime as for lysosomal zinc transport.")
parts: tuple[Component, ...] = (transport, supply, loss)
start: dict[Stock, Quantity] = {carrier: 1 * U, lumen: 0 * U}
