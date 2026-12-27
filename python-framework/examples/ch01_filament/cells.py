"""Two cells that differ in one starting fact."""

from cellmodel import Cell, Follows, T, U, at, compose, history, nothing, run

from . import expected
from .exchange import Exchange
from .skeleton import Skeleton

patch = Cell("patch", source="One filament, one end and one local region. All amounts are invented.")
F = patch.subject("F", "actin filament")
E = patch.subject("E", "fast-growing end", of=F, follows=Follows.POSITION)
L = patch.subject("L", "local region")
S = patch.subject("S", "spectrin")
A = patch.subject("A", "adducin assembly")
actin_in_F = patch.stock(F, "actin", U)
actin_in_L = patch.stock(L, "actin", U)

skeleton = Skeleton(filament=F, end=E, spectrin=S, adducin=A)
exchange = Exchange(capped=skeleton.capped, filament=actin_in_F, supply=actin_in_L)

model = compose(patch, skeleton, exchange)

cell_1 = run(
    model,
    label="cell 1, spectrin starts separate",
    until=3 * T,
    start={
        actin_in_F: 4 * U,
        actin_in_L: 4 * U,
        skeleton.partner: nothing,  # spectrin nearby and separate
        skeleton.bound: False,  # adducin available
        skeleton.capped: False,
    },
    waits_start_at_zero=True,
    observe=[
        at(1 * T, actin_in_F, actin_in_L, skeleton.capped),
        at(3 * T, actin_in_F, actin_in_L, skeleton.capped),
        history(exchange.add.total, exchange.remove.total),
    ],
    expectations=expected.CELL_1,
)

# Change one starting fact. Everything else is shared with the first run.
cell_2 = cell_1.changing(
    {skeleton.partner: F},
    label="cell 2, spectrin starts associated",
    expectations=expected.CELL_2,
)

# Try changing the question. Set both free-end rates to 1 U/T.
equal_rates = cell_1.with_parameters(
    {exchange.addition: 1 * U / T, exchange.loss: 1 * U / T},
    label="cell 1 with both rates 1 U/T",
    expectations=expected.EQUAL_RATES,
)
