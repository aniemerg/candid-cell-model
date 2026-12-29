"""R-HSA-1454757. Turnover of denatured extracellular type II material.

Select MMP2 and MMP9 among the event enzymes (PMIDs 2551898,
10809722, 8920930, 9092507). Model accessibility only after initial
collagenase cleavage and fragment unfolding, as for type I. Keep
all products of a trimer together, without assigning cleavage sites
or implying direct attack on native cartilage fibrils.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l02_col5_turnover import active as mmp9
from runs.contributions.l02_mmp13 import CollagenaseThree, ii
from runs.contributions.l02_mmp15 import active as mmp2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GelatinIIExposure(Component):
    source = "Assume 2 T unfolding as for type I and two exposed substrate pools/T."
    fragments: Stock = reads_amount(U)
    gelatin: Stock = reads_amount(U)
    unfold = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(gelatin, capacity=limit * gelatin, grant=proportional)
    expose = flow(source=fragments, target=gelatin, rate=unfold * fragments, publish_total=True)


class GelatinIIProcessing(CollagenaseThree):
    source = (
        "Retain 1/(U T) matrix capture. Assume 1 T occupied digestion "
        "for both gelatinases as for type I unit gelatinase hazard. "
        "Buffer metal ions and water. Return the occupied enzyme."
    )


gelatin, two, nine, peptides = states = tuple(
    cell.stock(cytosol, "matrix_type_ii_" + name, U)
    for name in ("gelatin_sets", "gelatin_mmp2", "gelatin_mmp9", "peptide_sets")
)
parts: tuple[Component, ...] = (
    GelatinIIExposure(fragments=ii, gelatin=gelatin),
    *(GelatinIIProcessing(free=enzyme, substrate=gelatin, held=bound, product=peptides,
                          finish=1 / T).named("gelatin_ii_" + tag)
      for tag, enzyme, bound in (("mmp2", mmp2, two), ("mmp9", mmp9, nine))),
)
# Compare type V processing across type II fragment inputs. Count
# each new state as three COL2A1 chains and each occupied gelatinase
# once in its own free plus occupied total.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
