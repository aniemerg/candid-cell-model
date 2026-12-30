"""At matched ORC1 export compare ASL arginine and fumarate supply
with and without ASS1. GOT1 can supply Asp at the expense of glutamate.
Each ligation retains both carbon skeletons and spends ATP to AMP and
PPi. ASL then partitions ten carbons into arginine and fumarate.
"""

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
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume assembly balances 1 U sites."),
    degradation(active, 0.05 / T, source="Borrow ARG1 illustrative lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


# ASS1 (UniProt P00966, RHEA:10932) supplies the cytosol pool read by
# ArgininosuccinateFormation.
# Delay cytosolic competence by one effective folding step. Direct one chain to the free
# pool before assembly of 4 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ASS1", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
