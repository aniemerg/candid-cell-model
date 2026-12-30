"""Follow a finite accessible RPS23 site cohort during oxygen competition.

Q8N543 rows 541669-71. PMC3964040 identifies RPS23 Pro62 and reports
over 95 percent hydroxylation on purified ribosomes from mouse liver
and multiple cell lines. Seed a newly available unmodified cohort only,
without resetting existing ribosomes or assigning a translation penalty.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_bbox1 import keto, succinate, gas
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rps23Hydroxylation(Component):
    source = (
        "Assume cytosolic access to newly made sites and Fe(II)-loaded "
        "OGFOD1. Borrow JMJD4's synthetic 0.5/T hazard at unit inputs. "
        "One O2 and one 2-oxoglutarate per prolyl hydroxylation. "
        "Omit uncoupled turnover and downstream assembly."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * enzyme * bare * donor * oxygen,
        per_cycle=[move(1, bare, modified), spend(1, oxygen), spend(1, donor),
                   form(1, product), form(1, gas)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_ogfod1", U)
bare = cell.stock(cytosol, "rps23_unmodified", U)
modified = cell.stock(cytosol, "rps23_hydroxypro62", U)
reaction = Rps23Hydroxylation(enzyme=enzyme, bare=bare, modified=modified, donor=keto,
                              oxygen=oxygen, product=succinate, gas=gas)
supply = synthesis(enzyme, 0.05 * U / T, source="Assume delivery balances loss at 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Borrow 20 T mean lifetime from JMJD4.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# At fixed eRF1 pulse add 0.25 U bare. Each modified RPS23 contributes
# one succinate and CO2, competing with eRF1 for both cosubstrates.
start: dict[Stock, Quantity] = {enzyme: 1 * U, bare: 0 * U, modified: 0 * U}


# OGFOD1 (UniProt Q8N543, RHEA:54156) supplies the cytosol pool read by Rps23Hydroxylation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "OGFOD1", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
