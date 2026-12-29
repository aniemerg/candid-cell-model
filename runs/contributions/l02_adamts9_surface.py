"""Q9P2N4. PMID 17403680 reports greater versican cleavage
with retained ADAMTS9 propeptide. Follow a defined proenzyme
cohort instead of an equal unspecified l02_adamts9 input. Keep
processed product separate to resolve V1 activity by state.
Represent several surface furin cuts by one processing event and
one propeptide fragment set. Assume release into nearby matrix.

Compare V1 cleavage and collagen XXIII shedding across surface
furin pulses. Sum free and occupied forms on both sides, including
the processing complex once toward each protease. Count one V1
per occupied form or versikine, excluding its matching tail.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_adamts1 import VersicanV1Cut, amino, tail, v1
from runs.contributions.l02_col23_surface import enzyme
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gas6 import GlaProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NineProcessing(GlaProcessing):
    source = "Assume FBN1 surface encounter and 1 T effective processing. Buffer water."


class NineVersican(VersicanV1Cut):
    source = (
        "Use common unit capture for V1. Assume 5 T per cut on surface "
        "and 10 T after release to test direction only. Magnitude unknown."
    )


pro, held, mature, fragment, early, late = states = tuple(
    cell.stock(cytosol, "adamts9_" + label, U) for label in (
        "surface_pro", "surface_furin_complex", "released_processed", "pro_fragments",
        "pro_v1", "processed_v1",
    )
)
parts: tuple[Component, ...] = (
    NineProcessing(pro=pro, enzyme=enzyme, held=held, mature=mature, peptide=fragment),
    synthesis(pro, 0 * U / T, source="Optional proenzyme delivery to cell surface."),
    *(part for name, pool, bound, k in (("pro", pro, early, 0.2), ("cut", mature, late, 0.1))
      for part in (
          Access(pool=pool).named("adamts9_" + name + "_access"),
          NineVersican(enzyme=pool, substrate=v1, bound=bound, residual=amino, released=tail,
                       finish=k / T).named("adamts9_" + name + "_v1"),
          degradation(pool, 0.05 / T, source="Borrow unbound ADAMTS9 20 T lifetime."),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
