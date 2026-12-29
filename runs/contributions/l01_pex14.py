"""Competitive PEX14 access on the existing peroxisomal import site.

O75381, PMID 21525035 and PMID 33484719. Human PEX14 contacts
microtubules and PEX5 can prevent binding. Kinesin can share the
lattice. Approximate one limiting PEX14 interface per vacant import
site, excluding PEX5 until detachment. Treat accessible polymer as
a nondepleting contact signal in the dilute peroxisome limit. No
new tubulin, transport velocity or delivery motor is inferred.

At fixed PEX5 and PEX7 cargo compare ACOT4 and ACAA1 import before
and after a cytosolic polymer pulse. Include tethered once in PEX14
site balance alongside available, cargo-bound and recycling states.
No conversion of PMID 29449567 hepatocyte lifetimes to T.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l08_pex5 import available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeroxisomeContact(Component):
    source = (
        "PMID 33484719. Assume rapid sampling of available tracks, "
        "1 T capture at unit polymer as for PTS1 docking and 2 T mean "
        "residence. PTS1 owns shared vacant site access."
    )
    vacant: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    attach = flow(source=vacant, target=tethered, rate=capture * vacant * lattice, publish_total=True)
    detach = flow(source=tethered, target=vacant, rate=release * tethered)


tethered = cell.stock(cytosol, "pex14_microtubule_contact_sites", U)
parts: tuple[Component, ...] = (
    PeroxisomeContact(vacant=available, lattice=polymer, tethered=tethered),
)
start: dict[Stock, Quantity] = {tethered: 0 * U}
