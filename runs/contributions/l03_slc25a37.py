"""Q9NYZ2 RHEA:28486 PMID 35513392. l01_iron already transfers
ferrous iron into the matrix as two ions per cytosolic ferritin-load
equivalent. Select the SLC25A37 share of that effective inner membrane
carrier pool. Do not duplicate its supply, loss or transport.
PMC2752562 reports ABCB10 stabilization of mitoferrin-1 during mouse
erythroid differentiation. Transfer the direction to human erythroblasts.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l01_iron import carrier, parts as iron_parts
from runs.contributions.l03_abcb10 import active
from runs.protein_turnover import Degradation


class MitoferrinStability(Component):
    source = (
        "Select erythroid context with fraction=1. Assume rapid "
        "interaction and complete protection of associated MFRN1, "
        "with half protection at 1 U available ABCB10 dimer. "
        "Approximate constant isoform fraction and independent "
        "biliverdin export. No ATP cost assigned to stabilization."
    )
    partner: Stock = reads_amount(U)
    loss: Flow = reads_flow(U / T)
    fraction = parameter(0, within=(0, 1))
    midpoint = parameter(1 * U, within=(0.001, 1000))
    protect = control(target=loss, replace=loss.baseline * (1 - fraction * partner / (midpoint + partner)))


retirement = next(p for p in iron_parts if isinstance(p, Degradation) and p.protein.key == carrier.key)
# With erythroid fraction enabled vary ABCB10 while holding delivery
# fixed. Compare ferritin loading and FECH input. Each extra transport
# extent adds two iron equivalents and removes one load equivalent.
parts: tuple[Component, ...] = (MitoferrinStability(partner=active, loss=retirement.degrade),)
start: dict[Stock, Quantity] = {}
