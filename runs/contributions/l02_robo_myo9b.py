"""Q13459. Does occupied ROBO1 reduce cortical RhoA hydrolysis?

PMID 26529257 reports ROBO intracellular domain association with
the MYO9B GAP domain and inhibition. Transfer the biochemical sign
only from transformed cells to an optional cortical cohort. SLIT2
remains extracellular. Select free cortical MYO9B after motor
arrival, with complete GAP exclusion while bound as a limiting
case. Assume one available receptor partner at a time, so SRGAP1
and MYO9B use different occupied receptors during residence.

At matched motor, track and receptor input vary extracellular
ligand. Compare l12_myo9b.reset, phosphate release and SRGAP1
capture. Add one motor, receptor and ligand per inhibited state.
No new motor steps or RhoA nucleotide exchange on binding.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_robo1 import occupied
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_myo9b import local
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RoboGapCapture(SkaPairing):
    source = "Borrow l12_big1_myo9b unit capture and 2 T release to isolate partner availability."


inhibited = cell.stock(cytosol, "slit2_robo1_cortical_myo9b", U)
parts: tuple[Component, ...] = (
    RoboGapCapture(first=occupied, second=local, pair=inhibited),
)
start: dict[Stock, Quantity] = {inhibited: 0 * U}
