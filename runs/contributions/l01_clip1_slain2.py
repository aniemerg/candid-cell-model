"""P30622 CLIP-170 and Q9P270 SLAIN2. Vary CLIP-170 at fixed SLAIN2
and ch-TOG (CKAP5) and compare polymerase held at growing ends,
soluble tubulin and IFT74 loading, and the dynactin that the same
EB1:CLIP-170 ends recruit.

PMID 21646404 (van der Vaart 2011, J Cell Biol 193:1083, interphase
cultured cells and purified proteins): the carboxy-terminal part of
SLAIN2 binds EBs, CLIPs and CLASPs, with the EB1 and CLIP-170
contacts characterized in detail, and its amino-terminal part binds
ch-TOG. Through these contacts SLAIN2 raises ch-TOG at plus ends and
stimulates processive polymerization. l01_slain2 reads CLASP1-held
ends as the cue and leaves EB and CLIP implicit. Here the
EB1:CLIP-170 end pair of l12_mapre1 is a second cue, for the
CLIP-170-positive fraction of the network.

Demonstrated: the CLIP-170 contact and the plus-end rise in ch-TOG
through the SLAIN2 contacts together. Assumed: that the CLIP-170
cue alone recruits with the same rates as the CLASP1 cue, and the
split of ends into two fractions. The end pair is read and kept, so
dynactin recruitment on it is not blocked: no exclusion between
SLAIN2 and dynactin on one CLIP-170 is shown. One SLAIN2 and one
ch-TOG per engaged unit, counted once toward each factor. Each
addition moves one dimer into the existing polymer. Mitotic
phosphorylation of SLAIN2, which stops these contacts, is not
modeled, so use this in interphase only. Hepatocyte SLAIN2 copies in
the entry do not set U.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ckap5 import ckap5, soluble, polymer
from runs.contributions.l01_slain2 import SlainPolymerase, factor
from runs.contributions.l12_mapre1 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ClipCuedPolymerase(SlainPolymerase):
    source = (
        "PMID 21646404 gives the contact and the direction, no "
        "rate. Reuse l01_slain2 unchanged: 1/(U T) capture of one "
        "ch-TOG by one SLAIN2, saturating in the cue with a 1 U "
        "midpoint, 2 T residence and 1/(U T) dimer addition, so "
        "that the two cues compete for SLAIN2 and ch-TOG on equal "
        "terms."
    )


# Owned here: SLAIN2:ch-TOG engaged at CLIP-170-positive ends. Free
# SLAIN2 keeps its owner. It gained a second user here, so its one
# policy was added in l01_slain2. ch-TOG, soluble dimers and polymer
# keep their owners. The engaged state has one route out, no policy.
engaged = cell.stock(cytosol, "clip170_tip_slain2_ckap5", U)
parts: tuple[Component, ...] = (
    ClipCuedPolymerase(factor=factor, cue=pair, enzyme=ckap5, engaged=engaged,
                       dimer=soluble, lattice=polymer).named("l01_clip170_cued_slain2_ckap5"),
)
start: dict[Stock, Quantity] = {engaged: 0 * U}
