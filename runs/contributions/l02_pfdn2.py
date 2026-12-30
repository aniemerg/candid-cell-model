"""Q9UHV9. Can PFDN6 supply limit the use of free PFDN2?

PMC11009110 and PMID 31738558 support shared subunit
membership in canonical and prefoldin-like assemblies. Keep a unit of
PFDN2 and PFDN6 per shared set as in l02_paq. Only allocate a set
when both subunits are available, allowing unmatched subunits to
retire. This pairing is bookkeeping, with no stable physical dimer
asserted. doi:10.1371/journal.pgen.1009183 motivates protection of
incorporated subunits. Use ACTB and tubulin as existing clients.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l02_paq import shared
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SharedSubunitSupply(Component):
    source = (
        "Assume unit encounter. Compare 0.5/T release to stable sets. "
        "Allow recycling until canonical PFD or PAQ incorporation. "
        "l02_paq allocates the shared sets."
    )
    two: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0 / T, nonnegative=True)
    allocate = cycle(rate=assembly * two * six,
                     per_cycle=[spend(1, two), spend(1, six), form(1, available)], publish_extent=True)
    recycle = cycle(rate=release * available,
                    per_cycle=[spend(1, available), form(1, two), form(1, six)])


two = cell.stock(cytosol, "free_pfdn2", U)
six = cell.stock(cytosol, "free_pfdn6", U)
parts: tuple[Component, ...] = (
    SharedSubunitSupply(two=two, six=six, available=shared),
    *(part for label, protein in (("pfdn2", two), ("pfdn6", six)) for part in (
        Access(pool=protein).named(label + "_access"),
        synthesis(protein, 0 * U / T, source="Optional cytosolic subunit pulse."),
        degradation(protein, 0.1 / T, source="Assume ASDURF 10 T lifetime before allocation."),
    )),
)
# Replace preloaded sets by individual subunits. Compare tubulin
# delivery to CCT and PAQ supply across PFDN6 inputs. Each set and
# each downstream assembled unit counts one of each after free loss.
start: dict[Stock, Quantity] = {two: 0 * U, six: 0 * U}


# PFDN2 (UniProt Q9UHV9, GO:0001540) supplies the cytosol pool read by SharedSubunitSupply.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PFDN2", two, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# PFDN6 (UniProt O15212, GO:0001540) supplies the cytosol pool read by SharedSubunitSupply.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_pfdn6 = expression_sources.replace_supply(
    parts, "PFDN6", six, route="rapid", existing_message=True,
)
parts = expression_birth_pfdn6.parts
start.update(expression_birth_pfdn6.start)
