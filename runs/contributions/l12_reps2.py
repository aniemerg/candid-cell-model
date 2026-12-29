"""PMID 12149250, POB1 counteracts PAG2-dependent reduction of
paxillin recruitment in CHO-IR cells. Transfer to human REPS2 and
ASAP1 as a conditional adhesion pulse. Test spatial exclusion,
not a claim that REPS2 and paxillin compete for the same motif.
Assume mobile targeting-competent ASAP1 can exchange with cortical
sites. Use existing supply, loss and dimer accounting.

Compare PXN:VCL tether formation and ARF5 access at matched ASAP1
across REPS2 inputs. Count one ASAP1 dimer in either contact and one
corresponding partner. Ignore mixed occupancy and actin engagement
until release of cytosolic paxillin.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_asap1_fip3 import asap
from runs.contributions.l01_parva_pxn import pxn
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AsapPartition(BAF45Binding):
    source = (
        "Assume one effective site per mobile dimer, 1/(U T) capture "
        "and 0.5/T release as for reversible focal contacts. Supply "
        "a closed REPS2 pulse. No direct change in GAP chemistry."
    )


reps, masked, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_reps2", "reps2_asap1_dimer", "asap1_dimer_cytosolic_pxn",
))
parts: tuple[Component, ...] = (
    AsapPartition(scaffold=asap, partner=reps, assembled=masked).named("reps2_asap1"),
    AsapPartition(scaffold=asap, partner=pxn, assembled=held).named("asap1_pxn"),
    # ASAP1 here and RalBP1 in l12b_reps2_rala both draw on free REPS2.
    Access(pool=reps).named("available_reps2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
