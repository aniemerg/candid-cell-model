"""R-HSA-8943959. PMID 21441952 observed two major fragments
in conditioned medium. Transfer this biochemical split only to
an optional extracellular SCUBE3 pulse. Count the CUB domain once
on either intact protein or C-terminal product. Restrict outputs
to protein accounting. Compare gelatinase access to collagen V.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col5_turnover import active as nine
from runs.contributions.l02_mmp15 import active as two
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScubeCleavage(AggrecanCollagenase):
    source = (
        "Assume one gelatinase per secreted polypeptide, equal "
        "capture at 1/(U T) and release at 0.2/T as for opticin. "
        "One EGF-repeat fragment and one CUB-bearing fragment per "
        "processed protein, ignoring secondary processing."
    )


intact, gel_a, gel_b, repeats, cub = states = tuple(
    cell.stock(cytosol, "external_scube3_" + name, U)
    for name in ("intact", "mmp2_bound", "mmp9_bound", "egf_repeats", "cub")
)
parts: tuple[Component, ...] = (
    Access(pool=intact).named("scube3_access"),
    *(ScubeCleavage(enzyme=e, substrate=intact, bound=h, residual=repeats, released=cub).named(label)
      for label, e, h in (("scube3_mmp2", two, gel_a), ("scube3_mmp9", nine, gel_b))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
