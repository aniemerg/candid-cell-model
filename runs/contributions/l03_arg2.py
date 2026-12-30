"""MAR08426 RHEA:20570 P78540. Imported Arg from SLC25A29
or ORC exchange can supply extrahepatic mitochondrial ARG2.
Keep urea local until transport is specified. Use an optional
active cohort independent of cytosolic ARG1 or hepatic CPS1.
"""

from runs.oligomerization import homomer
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
# ARG2 forms a 3-chain enzyme. Mature ARG2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
arg2_assembly = homomer(
    "ARG2", matrix, active, ((1, 1, 2), (1, 2, 3)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P78540 (ARG2), RHEA:20569. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(arg2_assembly.chain, 0 * U / T, source="Follow an optional preloaded extrahepatic cohort."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime slow relative to turnover."),
)
# At fixed import vary ARG2. Each C6N4 diverted from charging
# releases a C5N2 for OAT or export and a C1N2 retained as urea.
start: dict[Stock, Quantity] = {active: 0 * U, urea: 0 * U}


# ARG2 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "ARG2", arg2_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *arg2_assembly.parts)
start.update(arg2_assembly.start)
