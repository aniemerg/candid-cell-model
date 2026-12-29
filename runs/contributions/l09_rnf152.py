"""Q8N8N0, PMID 30514904, mammalian Rheb ubiquitination and USP4
reversal. Use the GDP pool produced by TSC2. Approximate stabilization
of the inactive state by barring exchange until deubiquitination.
Count modified + resting + loaded as the same 1 U Rheb cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_rheb import resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RhebRetention(Component):
    source = (
        "Use a single transfer on the lysosomal cytosolic face. "
        "Assume pooled UBE2D can supply the donor, without assigning "
        "an endogenous E2 preference. Borrow 1 T transfer and removal "
        "times at unit inputs from PEX5 tagging and nuclear USP4. "
        "Model a distinct local USP4 cohort in a permissive state."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    editor: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    retain = cycle(rate=transfer * ligase * donor * client,
                   per_cycle=[move(1, donor, discharged), move(1, client, held)])
    release = cycle(rate=hydrolysis * editor * held,
                    per_cycle=[spend(1, held), form(1, client), form(1, ub)])


ligase = cell.stock(cytosol, "lysosomal_surface_rnf152", U)
editor = cell.stock(cytosol, "rheb_accessible_usp4", U)
held = cell.stock(cytosol, "monoubiquitinated_rheb_gdp", U)
parts: tuple[Component, ...] = (
    RhebRetention(ligase=ligase, donor=charged, discharged=e2, client=resting,
                  held=held, editor=editor, ub=ubiquitin),
    Access(pool=resting).named("rheb_gdp_access"),
    *(synthesis(s, 0.1 * U / T, source="Assume local active arrival balancing 1 U.")
      for s in (ligase, editor)),
    *(degradation(s, 0.1 / T, source="Borrow nuclear USP4 mean lifetime of 10 T.")
      for s in (ligase, editor)),
)
start: dict[Stock, Quantity] = {ligase: 1 * U, editor: 1 * U, held: 0 * U}
