"""A matrix pulse of ADP-ribosylated glutamate sites supplies NUDT9.

Exclude the SIRT4 candidate thiols and lipoyl product, whose linkages
differ. Count tagged plus restored sites for protein balance. Each released
ADP-ribose yields one ribose phosphate and one shared matrix AMP upon
hydrolysis, without consuming the cytosolic ADPRM substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_rars2 import amp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MatrixAdprRelease(Component):
    source = (
        "Q9BQ69 row 646289 IDA PMID 23474714. Assume matrix-accessible "
        "ester-linked substrate. UniProt Q9BW91 EC 3.6.1.13 and Reactome "
        "R-HSA-2393930 support mitochondrial NUDT9 hydrolysis. Assume "
        "buffered water and Mg, low-load 1 T conversion per step at unit "
        "enzyme, resolving transient free ADP-ribose over a 4 T pulse."
    )
    hydrolase: Stock = reads_amount(U)
    pyrophosphatase: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    r5p: Stock = reads_amount(U)
    removal = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # NUDT9 Q9BW91, human apparent Km 100 uM for ADP-ribose, PMID 11385575.
    # Assume 10 micromolar per U for adp_ribose. Retain the original low-substrate slope.
    apparent_nudt9_free = parameter(10 * U, within=(1e-8, 100000))
    release = cycle(rate=removal * hydrolase * tagged,
                    per_cycle=[spend(1, tagged), form(1, restored), form(1, free)])
    split = cycle(rate=(cleavage * pyrophosphatase * free)
                 * apparent_nudt9_free / (apparent_nudt9_free + free),
                  per_cycle=[spend(1, free), form(1, amp), form(1, r5p)], publish_extent=True)


macrod1 = cell.stock(matrix, "active_macrod1", U)
nudt9 = cell.stock(matrix, "active_nudt9", U)
tagged = cell.stock(matrix, "protein_glutamate_adpr", U)
restored = cell.stock(matrix, "restored_protein_glutamate", U)
free = cell.stock(matrix, "adp_ribose", U)
r5p = cell.stock(matrix, "ribose_5_phosphate", U)
route = MatrixAdprRelease(hydrolase=macrod1, pyrophosphatase=nudt9, tagged=tagged,
                          restored=restored, free=free, amp=amp, r5p=r5p)
parts: tuple[Component, ...] = (
    route,
    *(rule for catalyst in (macrod1, nudt9) for rule in (
        synthesis(catalyst, 0.05 * U / T, source="Assume active supply balancing 1 U."),
        degradation(catalyst, 0.05 / T, source="Assume slow retirement over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {macrod1: 1 * U, nudt9: 1 * U, tagged: 0 * U, restored: 0 * U, free: 0 * U, r5p: 0 * U}


# NUDT9 (UniProt Q9BW91, RHEA:10412) supplies the matrix pool read by MatrixAdprRelease.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_nudt9 = measured_lifetime("NUDT9", nudt9)
parts = life_nudt9.renew(parts)
start.update(life_nudt9.start)
expression_birth = expression_sources.replace_supply(
    parts, "NUDT9", life_nudt9.arrival, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
