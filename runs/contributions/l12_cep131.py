"""Q9UPN4. PMID 24550735 separates PCM1–AZI1–BBS4 material
from assembled coats by fractionation. AZI1 loss increased BBSome
entry into cilia. Test retention of free BBS4 on PCM1 as one
explanation during assembly. No capture of completed BBSomes or
assumption that AZI1 is dispensable for cilium formation.

Use the l01_bbs5 open-coat pulse with established cilia. Compare
closure and BBS2 entry at matched PCM1 and variable CEP131. The
retained stock contains one PCM1 opportunity, BBS4 and CEP131 each.
Hepatocyte PCM1 lifetime does not set contact residence.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_bbs4_satellite import SatelliteBridge, bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteRetention(SatelliteBridge):
    source = (
        "Assume one AZI1 per satellite-associated BBS4. Transfer "
        "PCM1 encounter 1/(U T) and release 0.5/T. Assume AZI1 "
        "release precedes dynactin recruitment or BBS4 departure. "
        "This contact does not establish direct competition."
    )


mobile = cell.stock(cytosol, "satellite_accessible_cep131", U)
held = cell.stock(cytosol, "pcm1_bbs4_cep131", U)
parts: tuple[Component, ...] = (
    SatelliteRetention(receptor=bound, sites=mobile, occupied=held),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, held: 0 * U}
