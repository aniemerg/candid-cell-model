"""Q9H173/Q96JP0, PMIDs 33398168 and 33398170. Test FEM1C
capture of a separately supplied SIL1 cohort that missed ER entry.
The recognition evidence does not determine the incidence or
timing of cytosolic exposure. Never withdraw luminal SIL1 from
BiP or infer that ubiquitination occurs across the ER membrane.

At equal soluble FEM1 client pulse vary misplaced SIL1. Follow
available FEM1C, FEM1A use and shared proteasome occupancy.
Count one SIL1 through each state including peptide equivalents,
one ligase assembly per held client, one precharged package spent
on tagging and one proteasome per occupied state.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_fem1a import Delivery, p
from runs.contributions.l09_fem1c import Fem1cCapture, active, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MislocalizedSilOne(Fem1cCapture):
    source = "Match FEM1C soluble cohort capture, escape and package transfer pending intact client kinetics."


client, held, tagged, busy, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mislocalized_sil1", "fem1c_sil1", "tagged_sil1", "proteasome_sil1", "sil1_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    MislocalizedSilOne(free=active, client=client, complexed=held, donor=donor, tagged=tagged),
    p.Access(pool=held).named("fem1c_sil1_access"),
    Delivery(extracted=tagged, available=p.free, occupied=busy).named("deliver_sil1"),
    p.Process(bound=busy, free=p.free, products=products).named("process_sil1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
