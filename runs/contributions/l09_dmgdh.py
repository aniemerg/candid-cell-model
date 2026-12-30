"""THF-coupled matrix demethylation during a synthetic dimethylglycine pulse.

Q9UI17 rows 745236–745239 describe the hydrolytic net reaction. Model
only the THF-trapped branch from PMID 27486859 (recombinant human enzyme).
Each sarcosine formed leaves one carbon on folate for MTHFD2L. Reduced
ETF enters ETFDH. Compare with enzyme supply absent and initial enzyme
depleted, counting two ETF radicals per new C1 before downstream removal.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l02_mthfd2l import methylene
from runs.contributions.l10_etf import oxidized, radical
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DimethylglycineOxidation(Component):
    source = (
        "PMID 27486859, matrix FAD holoenzyme retained. Follow l10_etf "
        "two one-electron acceptors, buffered protons. Assume local linear "
        "dependence on THF, borrowing MCAD encounter scale at 1 U THF. "
        "No inference of ETF rates from artificial electron acceptors."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    folate: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    encounter = parameter(0.2 / (U * U * U * T), nonnegative=True)
    transfer = cycle(
        rate=encounter * enzyme * donor * folate * acceptor,
        per_cycle=[move(1, donor, product), move(1, folate, loaded),
                   move(2, acceptor, reduced)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_dmgdh", U)
dmg = cell.stock(matrix, "dimethylglycine", U)
sarcosine = cell.stock(matrix, "sarcosine", U)
thf = cell.stock(matrix, "tetrahydrofolate", U)
reaction = DimethylglycineOxidation(
    enzyme=active, donor=dmg, product=sarcosine, folate=thf, loaded=methylene,
    acceptor=oxidized, reduced=radical,
)
supply = synthesis(active, 0.1 * U / T, source="Assume maturation balances loss at 1 U.")
loss = degradation(active, 0.1 / T, source="Borrow IVD illustrative 10 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Unit pulse and matched unloaded folate. Count newly released sarcosine only.
start: dict[Stock, Quantity] = {active: 1 * U, dmg: 1 * U, thf: 1 * U, sarcosine: 0 * U}


# DMGDH (UniProt Q9UI17) supplies the matrix pool read by DimethylglycineOxidation.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_dmgdh = measured_lifetime("DMGDH", active)
parts = life_dmgdh.renew(parts)
start.update(life_dmgdh.start)
expression_birth = expression_sources.replace_supply(
    parts, "DMGDH", life_dmgdh.arrival, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
