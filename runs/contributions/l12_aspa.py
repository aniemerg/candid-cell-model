"""Cytosolic N-acetylaspartate hydrolysis contributes to the ACY1 acetate pool.

R03 P45381 272366 (activity, EXP), 272382 (cytosol, IDA). Recombinant
human ASPA in yeast, PMC2566822 Fig 2, coupled L-aspartase assay: sigmoidal
low-substrate activity and appreciable inhibition above 0.75 mM. Borrow
the shape and use this approximate onset as a peak for illustration.
Only the local NAA pulse assumes 1 U corresponds to 0.75 mM. Acetate is
available for activation, with no assumed conversion yield to acetyl-CoA.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_aspg import asp as aspartate
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Aspartoacylase(Component):
    source = (
        "P45381. Water buffered. Count active zinc-loaded enzyme equivalents. "
        "Choose a normalized empirical response 4x²/(1+x²+2x³), maximal at "
        "x=1, with an illustrative peak turnover of 1/T. No fitted Hill "
        "coefficient or inference about inhibitory site stoichiometry."
    )
    enzyme: Stock = reads_amount(U)
    naa: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    aspartate: Stock = reads_amount(U)
    peak = parameter(1 * U)
    turnover = parameter(1 / T, nonnegative=True)
    _x = naa / peak
    _response = 4 * _x * _x / (1 + _x * _x + 2 * _x * _x * _x)
    hydrolyze = cycle(
        rate=turnover * enzyme * _response,
        per_cycle=[spend(1, naa), form(1, acetate), form(1, aspartate)],
        publish_extent=True,
    )


naa = cell.stock(cytosol, "n_acetylaspartate", U)
active = cell.stock(cytosol, "active_aspa", U)
reaction = Aspartoacylase(enzyme=active, naa=naa, acetate=acetate, aspartate=aspartate)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=active).named("l12_active_aspa_access"),
    synthesis(active, 0.025 * U / T, source="Balance 0.25 U active ASPA on the ACY1 pool scale."),
    degradation(active, 0.1 / T, source="Assume 10 T mean lifetime including activity loss."),
)
# Add an NAA pulse to isolate release via reaction.hydrolyze.extent.
start: dict[Stock, Quantity] = {active: 0.25 * U, naa: 0 * U}
