"""MAR08426 RHEA:20570 P78540. Imported Arg from SLC25A29
or ORC exchange can supply extrahepatic mitochondrial ARG2.
Keep urea local until transport is specified. Use an optional
active cohort independent of cytosolic ARG1 or hepatic CPS1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_cps1 import ornithine
from runs.contributions.l03_rars2 import arginine
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixArginase(Component):
    source = (
        "PMID 11370664 purified recombinant human ARG2 apparent "
        "arginine Km approximately 4.8 mM at physiological pH. "
        "Locally assume 1 mM per U Arg, one turnover/T per active "
        "site on Mn-loaded trimers at saturation and buffered water."
    )
    sites: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    urea: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    split = cycle(rate=k * sites * arg / (4.8 * U + arg),
                  per_cycle=[move(1, arg, orn), form(1, urea)], publish_extent=True)


active = cell.stock(matrix, "active_arg2_sites", U)
urea = cell.stock(matrix, "urea", U)
route = MatrixArginase(sites=active, arg=arginine, orn=ornithine, urea=urea)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Follow an optional preloaded extrahepatic cohort."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime slow relative to turnover."),
)
# At fixed import vary ARG2. Each C6N4 diverted from charging
# releases a C5N2 for OAT or export and a C1N2 retained as urea.
start: dict[Stock, Quantity] = {active: 0 * U, urea: 0 * U}


# ARG2 (UniProt P78540, RHEA:20569) supplies the matrix pool read by MatrixArginase.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Direct one chain to the free
# pool before assembly of 3 copies. Only the assembled pool supplies activity.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ARG2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
