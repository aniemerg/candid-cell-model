"""Human-GEM MAR00648. UniProt Q9HBU6 ETNK1 specifically
phosphorylates ethanolamine. SLC44A1 and FLVCR2 feed the shared
cytosolic pool. In contrast to the common CHKB site, omit choline
binding here. PCYT2 and PHOSPHO1 compete for the phosphomonoester.
Count one ethanolamine moiety before and after each ATP transfer.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs import expression_sources
from runs.contributions.l06_chkb import ethanolamine, phosphoethanolamine
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EthanolamineKinase(Component):
    source = (
        "RHEA:13070. Borrow 0.5 U ethanolamine midpoint of CHKB at "
        "zero choline and unit turnover per T at 1 U ATP. Assume ATP "
        "half response at 0.5 U with Mg and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1.5 / T, nonnegative=True)
    trap = cycle(rate=turnover * enzyme * head / (head + 0.5 * U) * atp / (atp + 0.5 * U),
                 per_cycle=[move(1, head, activated), move(1, atp, adp)],
                 publish_extent=True)


active = cell.stock(cytosol, "active_etnk1", U)
reaction = EthanolamineKinase(enzyme=active, head=ethanolamine, activated=phosphoethanolamine,
                             atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }


# ETNK1 (UniProt Q9HBU6, RHEA:13069) supplies the cytosol pool read by EthanolamineKinase.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ETNK1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
