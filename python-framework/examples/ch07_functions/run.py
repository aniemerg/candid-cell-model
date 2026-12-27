"""Try changing only the target of the control."""

from cellmodel import Cell, amol, compose, run, s

from .rna import Repression, Turnover

cell = Cell("cell", source="One cell holding a divisible amount of one RNA.")
here = cell.subject("cytoplasm", "compartment")
R = cell.stock(here, "RNA", amol)

turnover = Turnover(rna=R)

on_production = Repression(target=turnover.make)
on_removal = Repression(target=turnover.remove)

no_control = run(compose(cell, turnover), label="no control", until=2 * s, start={R: 4 * amol})

# The same start, with the control wired to one flow or to the other.
scale_production = no_control.with_model(
    compose(cell, turnover, on_production), label="scale production"
)
scale_removal = no_control.with_model(compose(cell, turnover, on_removal), label="scale removal")

# Two unrelated controls that both replace the same rate.
second = Repression(target=turnover.make).named("second_repression")
two_controls = no_control.with_model(
    compose(cell, turnover, on_production, second), label="two controls on production"
)
