"""R-HSA-8848930, PMID 10913193. Nuclear entry mechanism
unresolved. Use cytosolic Tyr342-phosphorylated PTK6 as classified
by l10_srms. Allow a mobile fraction to leave adhesions during an
optional redistribution window. Exclude Tyr447-inhibited kinase.
Transfer intact kinase with its existing phosphate and no inferred
carrier or chemical reaction. Existing turnover owners retained.

Compare the same kinase pulse with redistribution closed or open
for paxillin phosphorylation, SRMS inhibition and Sam68 binding.
Include nuclear complexes in kinase totals and count transferred
kinase once, with no direct change to total active kinase.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_sam68 import kinase
from runs.contributions.l10_ptk6 import active


class Ptk6Entry(Component):
    source = "Off for localized adhesion pulses. Assume 2 T entry during mobile windows as for SFPQ exchange."
    available: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    mobile = parameter(0, within=(0, 1))
    exchange = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=available, target=nuclear, rate=mobile * exchange * available,
                 publish_total=True)


route = Ptk6Entry(available=active, nuclear=kinase)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
