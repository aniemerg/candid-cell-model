"""Distinguish slowed tRNA access from assay response and a hard plateau.

Commit c23a390b4 predicted late Tyr too high. A fixed inaccessible pool
then underestimated both Tyr values at 16 h. Fit slow opening of G34 tRNA
or an acid-gel response coefficient. Both apply across concentrations.
In the assay model Q intermediates from APB remain on their absolute scale.
These data were already inspected, so all curve omissions are retrospective.
"""
from .measures import OUT
from .pulse import Choice
from .revise_pulse import run

OPTIONS = (
    Choice("two_rates", protection="independent", reversible=True),
    Choice("mix_tyr", protection="tyr", reversible=True),
    Choice("acid_signal", protection="independent", observation_only=True),
    Choice("array_two_rates", "array", "census", protection="independent", reversible=True),
    Choice("sequence_two_rates", "sequence", "census", protection="independent", reversible=True),
    Choice("array_ratio_two_rates", "array_ratio", protection="independent", reversible=True),
    Choice("sequence_ratio_two_rates", "sequence_ratio", protection="independent", reversible=True),
)


def calibrate(destination=OUT / "accessibility"):
    run(destination, choices=OPTIONS)


if __name__ == "__main__":
    calibrate()
