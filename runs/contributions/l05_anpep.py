"""MAR04329 RHEA:28784. PMC7150183 reviews Cys-Gly hydrolysis
and renal and intestinal aminopeptidase N. Select surface P15144
in an optional brush border cohort. Use only GGT1-derived external
substrate, competing with DPEP1 and reverse gamma-glutamyl transfer.
Each cleavage supplies one bath cysteine and one glycine for uptake.
Assume competent zinc sites, buffered water and 1/(U T) dilute
hydrolysis with the same 10 T residence as DPEP1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l10_ggt1 import pair, cys_o, glycine


class SurfaceCysGlyCleavage(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cys_o: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=cleavage * active * pair,
                  per_cycle=[spend(1, pair), form(1, cys_o), form(1, glycine)],
                  publish_extent=True)


active = cell.stock(cytosol, "surface_active_anpep", U)
reaction = SurfaceCysGlyCleavage(
    active=active,
    pair=pair,
    cys_o=cys_o,
    glycine=glycine,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
