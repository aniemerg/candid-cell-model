"""Q8TBG4 RHEA:17889. Conditional mitochondrial ETNPPL cohort.

Assume matrix exposure, consistent with the prediction for NCBI Gene
64850. Supply phosphoethanolamine on that side explicitly. Access from
the cytosolic Kennedy pathway is unresolved. ALDH2 oxidizes the extra
acetaldehyde to acetate for ACSS1. Keep the generic background carbonyl
cohort separate and assume low active-site occupancy in both reactions.
Each cleavage releases one matrix ammonium and one inorganic phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.destinations import tetramer
from runs.contributions.l01_nit2 import ammonium
from runs.contributions.l03_oxidation import AldehydeOxidation, nad, nadh
from runs.contributions.l03_sirt3 import acetate
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EthanolamineCleavage(Component):
    source = (
        "PMID 22241472 at pH 7.4, Km 680 micromolar and Vmax 1.46 "
        "micromol/min/mg. Assume 1 mM per U substrate, buffered PLP "
        "and water. Without an enzyme mass conversion use 1/T turnover "
        "to resolve a transient aldehyde pulse before ALDH2 clearance."
    )
    enzyme: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cleave = cycle(
        rate=turnover * enzyme * head / (0.68 * U + head),
        per_cycle=[spend(1, head), form(1, aldehyde), form(1, nitrogen), form(1, pi)],
        publish_extent=True,
    )


message = cell.stock(cytosol, "etnppl_mrna", U)
engaged = cell.stock(cytosol, "etnppl_ribosomes", U)
active = cell.stock(matrix, "active_etnppl_sites", U)
head = cell.stock(matrix, "phosphoethanolamine", U)
aldehyde = cell.stock(matrix, "acetaldehyde", U)
# Assume rapid import and PLP binding after translation.
production = tr.Translation(message=message, free=tr.free, engaged=engaged,
                            product=active).named("translate_etnppl")
cleavage = EthanolamineCleavage(enzyme=active, head=head, aldehyde=aldehyde,
                               nitrogen=ammonium, pi=phosphate)
oxidation = AldehydeOxidation(enzyme=tetramer, substrate=aldehyde, product=acetate,
                              oxidized=nad, reduced=nadh).named("oxidize_etnppl_acetaldehyde")
parts: tuple[Component, ...] = (
    production, cleavage, oxidation,
    degradation(active, 0.05 / T, source="Borrow ACSS1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, active: 0 * U, head: 0 * U, aldehyde: 0 * U,
}
