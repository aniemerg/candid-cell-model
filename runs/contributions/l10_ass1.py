"""At matched ORC1 export compare ASL arginine and fumarate supply
with and without ASS1. GOT1 can supply Asp at the expense of glutamate.
Each ligation retains both carbon skeletons and spends ATP to AMP and
PPi. ASL then partitions ten carbons into arginine and fumarate.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_aspg import asp
from runs.contributions.l03_orc1 import citrulline
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_asl import substrate
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArgininosuccinateFormation(Component):
    source = (
        "P00966, Human-GEM MAR03811, purified human liver synthetase "
        "Biochemistry 18 (1979) 5353-5356. Use competent sites with Mg "
        "available and buffered protons. Assume independent 1 U half "
        "scales, 1/T maximum and no privileged channel to ASL. "
        "Specific activity lacks mass and clock conversion."
    )
    sites: Stock = reads_amount(U)
    cit: Stock = reads_amount(U)
    aspartate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ligate = cycle(
        rate=turnover * sites * cit / (cit + 1 * U) * aspartate / (aspartate + 1 * U)
             * atp / (atp + 1 * U),
        per_cycle=[move(1, cit, product), spend(1, aspartate), move(1, atp, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ass1_sites", U)
route = ArgininosuccinateFormation(sites=active, cit=citrulline, aspartate=asp,
                                   product=substrate, atp=atp_c, amp=amp, ppi=ppi)
# ASS1 forms a 4-chain enzyme. Mature ASS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
ass1_assembly = homomer(
    "ASS1", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P00966 (ASS1), RHEA:10932, PMID 18323623. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(ass1_assembly.chain, 0.05 * U / T, source="Assume assembly balances 1 U sites."),
    degradation(active, 0.05 / T, source="Borrow ARG1 illustrative lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


# ASS1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "ASS1", ass1_assembly.chain, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *ass1_assembly.parts)
start.update(ass1_assembly.start)
