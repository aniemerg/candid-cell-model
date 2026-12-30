"""PAPSS2 shares cytosolic sulfate and APS with PAPSS1.

O95340 RHEA:18133 and PMID 34818583, human ATP sulfurylase domain
with APS. doi:10.1111/febs.12252 describes substrate inhibition via
an ADP-APS dead end. Approximate that shape for active PAPSS2 homodimers.
No channeling, heterodimer formation or inference of tissue compensation.
Track sulfate through APS, PAPS, transport and transfer. The first ATP
contributes the adenosine moiety and PPi, the second yields ADP.

R-HSA-174392: APS also holds back the sulfurylase that made it.
The 0.015 U half-inhibition scale is borrowed from human PAPSS1
(PMID 15065880, derivation in l08_slc13a1) and assumed for PAPSS2,
whose own constant was not found. Implemented without execution.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_slc13a1 import inside, aps
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_sult2b1 import paps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfateDonorSynthesis(Component):
    source = (
        "Assume forward sulfurylase under PPi clearance, buffered H+, "
        "unit substrate scales and 1/T per active site for both domains "
        "to match dilute PAPSS1. Assume inhibition scale 4 U giving a "
        "peak at 2 U APS. No concentration or T mapping."
    )
    enzyme: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    sulfurylase = parameter(1 / T, nonnegative=True)
    kinase = parameter(1 / T, nonnegative=True)
    inhibition = parameter(4 * U, within=(0.001, 1000))
    product_half = parameter(0.015 * U, within=(0.0001, 1000))
    _available = enzyme * atp / (1 * U + atp)
    _denominator = 1 * U + intermediate + intermediate * intermediate / inhibition
    activate = cycle(
        # product_half stays positive, so the divisor is never zero.
        rate=sulfurylase * _available * sulfate / (1 * U + sulfate) / (1 + intermediate / product_half),
        per_cycle=[move(1, sulfate, intermediate), spend(1, atp), form(1, ppi)],
        publish_extent=True,
    )
    phosphorylate = cycle(
        rate=kinase * _available * intermediate / _denominator,
        per_cycle=[move(1, intermediate, donor), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_papss2_sites", U)
parts: tuple[Component, ...] = (
    SulfateDonorSynthesis(enzyme=active, sulfate=inside, intermediate=aps,
                          donor=paps, atp=atp_c, adp=adp_c, ppi=ppi),
    Access(pool=aps).named("cytosolic_aps_access"),
    synthesis(active, 0.05 * U / T, source="Borrow PAPSS1 steady supply in a coexpressing cell."),
    degradation(active, 0.05 / T, source="Borrow PAPSS1 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_papss2 = measured_lifetime("PAPSS2", active)
parts = life_papss2.renew(parts)
start.update(life_papss2.start)
