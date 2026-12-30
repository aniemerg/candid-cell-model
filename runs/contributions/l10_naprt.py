"""Q6XQN6 RHEA:36163. Entry to the Preiss-Handler route.

PMID 21742010 human NAPRT, apparent Km 44.3 µM nicotinate and
22.1 µM PRPP with 3 mM ATP. Use the NMNAT1 convention 100 µM/U.
Assume rapid nuclear exchange of PRPP and NaMN. QPRT and NAPRT
compete for PRPP and both supply NMNAT1, which feeds NADSYN1.
One ATP hydrolysis per productive transfer, with PPi from PRPP.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nmnat1 import namn
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class NicotinateSalvage(Component):
    source = (
        "Approximate the low-load ATP-supported regime. Omit inhibition "
        "at high substrate saturation and assume permissive phosphate. "
        "Use 1 U ATP midpoint and 1/T turnover with independent occupancy. "
        "Keep the measured apparent affinities fixed away from 3 mM ATP."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    ribose: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * acid / (0.443 * U + acid)
        * ribose / (0.221 * U + ribose) * atp / (1 * U + atp),
        per_cycle=[spend(1, acid), spend(1, ribose), spend(1, atp), form(1, product),
                   form(1, adp), form(1, pi), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_naprt", U)
nicotinate = cell.stock(cytosol, "nicotinate", U)
reaction = NicotinateSalvage(
    enzyme=active, acid=nicotinate, ribose=prpp, product=namn,
    atp=atp_c, adp=adp_c, pi=phosphate_c, ppi=ppi,
)
# NAPRT (UniProt Q6XQN6, RHEA:36163) supplies the cytosol pool read by NicotinateSalvage.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "NAPRT", active, 0.1 * U / T,
    source='Assume balanced maturation at 1 U active enzyme.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, nicotinate: 0 * U}
start.update(expression_birth.start)
