"""Q9Y5Q5 PMID 20489134 human proBNP mass spectrometry identified
BNP(4-32) after corin cleavage. Select a finite extracellular pulse
with accessible cleavage region. Track the complementary N-terminal
fragment separately. Do not pool the product with furin-derived
BNP(1-32) or assign equal NPR1 activity. Compare proANP cleavage
and NPR1-driven cGMP at equal PCSK6 input. Occupied enzyme cannot
process proANP or retire. One corin per held precursor, with assumed
unit encounter and 1 T processing borrowed from proANP. Buffer water."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l12_hand2 import corin
from runs.contributions.l09_turnover import Access


class CorinCompetition(Component):
    source = __doc__
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    bnp: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    catalysis = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=encounter * enzyme * precursor,
                    per_cycle=[spend(1, enzyme), spend(1, precursor), form(1, held)],
                    publish_extent=True)
    process = cycle(rate=catalysis * held,
                    per_cycle=[spend(1, held), form(1, enzyme), form(1, fragment), form(1, bnp)],
                    publish_extent=True)


precursor = cell.stock(cytosol, "accessible_pro_bnp_outside", U)
held = cell.stock(cytosol, "corin_pro_bnp", U)
fragment = cell.stock(cytosol, "corin_pro_bnp_n_terminal", U)
bnp = cell.stock(cytosol, "bnp_4_32_outside", U)
reaction = CorinCompetition(
    precursor=precursor,
    held=held,
    fragment=fragment,
    bnp=bnp,
    enzyme=corin,
)
parts: tuple[Component, ...] = (reaction, Access(pool=corin).named("surface_corin_access"),)
start: dict[Stock, Quantity] = {
    precursor: 0 * U,
    held: 0 * U,
    fragment: 0 * U,
    bnp: 0 * U,
}
