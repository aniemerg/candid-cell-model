"""Q86UP2. PMID 34912111 supports KTN1 preference for perinuclear
polyglutamylated microtubules in cultured cells. Select TTLL13-derived
long-tail junctions for an interphase ER cohort with the background
junction input off. Human hepatocyte totals and 55.6-56.6 h lifetimes
(PMIDs 35579278, 29449567) do not specify accessible ER contacts or T.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_spast import junctions
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PerinuclearAnchor(SkaPairing):
    source = (
        "Assume one accessible ER kinectin unit per junction. Model "
        "physical occlusion of severing while anchored as a hypothesis, "
        "without direct spastin inhibition. Match l01_ccsap encounter "
        "1/(U T) and 2 T mean residence. Closed pulse."
    )


free = cell.stock(cytosol, "er_ktn1_contacts", U)
held = cell.stock(cytosol, "er_ktn1_long_glu_junction", U)
parts: tuple[Component, ...] = (
    PerinuclearAnchor(first=free, second=junctions, pair=held),
)
# At matched TTLL13 input compare spastin-created ends across KTN1.
# Held contributes one intact junction and five attached glutamates.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
