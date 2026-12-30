"""P11172 GO:0004588 and RHEA:11596. UniProt P11172 describes
two domains on one human protein. Use the same active UMPS amount
for both steps and leave OMP free. The shared l09_uck1 CMPK1 route
phosphorylates UMP from this and salvage pathways (P30085).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l02_dolichol import ump
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_cad import orotate
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_uck1 import cmpk1  # Re-export the shared kinase.
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PyrimidineCompletion(Component):
    source = (
        "Assume rapid nucleocytosolic PRPP exchange. Share with salvage "
        "at two pool turnovers per T. Forward operation with buffered Mg "
        "and protons. Assume 1 T at unit partners for each step to match "
        "the shared NDP kinase timescale. No physical seconds calibration."
    )
    synthase: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    ribose: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    addition = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(rate=addition * synthase * base * ribose,
                   per_cycle=[spend(1, base), spend(1, ribose), form(1, intermediate), form(1, released)])
    decarboxylate = cycle(rate=removal * synthase * intermediate,
                          per_cycle=[move(1, intermediate, mono), form(1, carbon)], publish_extent=True)


umps = cell.stock(cytosol, "active_umps", U)
omp = cell.stock(cytosol, "orotidine_monophosphate", U)
completion = PyrimidineCompletion(synthase=umps, base=orotate, ribose=prpp,
                                  released=ppi, intermediate=omp, mono=ump, carbon=gas)
parts: tuple[Component, ...] = (
    completion,
    synthesis(umps, 0.1 * U / T, source="Assume steady supply at one U."),
    degradation(umps, 0.1 / T, source="Borrow 10 T DHODH model lifetime."),
)
start: dict[Stock, Quantity] = {umps: 1 * U, omp: 0 * U}


# UMPS (UniProt P11172, RHEA:10380) supplies the cytosol pool read by PyrimidineCompletion.
# Assume effective cytosolic competence at chain release. Direct one chain to the free pool
# before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "UMPS", umps, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
