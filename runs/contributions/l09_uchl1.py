"""Can releasing a tag and binding free ubiquitin have opposing effects?

R03 P09936 GO:0004843 EXP 150068–73 and reviewed UniProt P09936
Catalytic activity support short C-terminal adducts. Use an accessible
single-ubiquitin peptide pulse shared with UCHL3, not an inferred intact
protein substrate. Return ubiquitin to the pool accessible to UBA6.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_uchl3 import adduct, peptide
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Recycling(Component):
    source = (
        "PMID 12913066, neuronal monoubiquitin binding and stabilization. "
        "Assume bound enzyme temporarily unavailable to cleave adducts and "
        "bound ubiquitin unavailable to E1. Borrow UCHL3 low-load scale for "
        "the matched comparison and assume 1 T binding at 1 U and 2 T "
        "retention. No measured rate equivalence or free ubiquitin loss."
    )
    active: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    adduct: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=activity * active * adduct,
        per_cycle=[spend(1, adduct), form(1, peptide), form(1, free)],
        publish_extent=True,
    )
    retain = cycle(
        rate=binding * active * free,
        per_cycle=[spend(1, active), spend(1, free), form(1, held)],
    )
    release = cycle(
        rate=dissociation * held,
        per_cycle=[spend(1, held), form(1, active), form(1, free)],
    )


active = cell.stock(cytosol, "free_uchl1", U)
held = cell.stock(cytosol, "uchl1_bound_monoubiquitin", U)
recycling = Recycling(active=active, held=held, adduct=adduct, peptide=peptide, free=ubiquitin)
parts: tuple[Component, ...] = (
    recycling, Access(pool=adduct).named("ub_adduct_access"),
    Access(pool=ubiquitin).named("free_ubiquitin_access"), Access(pool=active).named("uchl1_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced renewal at 1 U free enzyme."),
    degradation(active, 0.1 / T, source="Assume 10 T free lifetime, bound enzyme protected."),
)
# Add held to both enzyme and ubiquitin balances. The pulse itself starts in l09_uchl3.
start: dict[Stock, Quantity] = {active: 1 * U, held: 0 * U}
