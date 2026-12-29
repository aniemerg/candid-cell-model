"""UPB-Q02078-Q14814. A MEF2A:MEF2D pair is the limiting GLUT4 element unit.

The two records listed for this pair were checked and do not support
it. PMID 10523670 concerns HDAC4 with MEF2C, and PMID 21030595 concerns
DBC1 with HDAC3. The pairing itself rests on Mora and Pessin 2000
(J Biol Chem 275:16323; rodent heart, skeletal muscle and adipose
nuclear extracts), from memory and not re-read here: the complex on the
GLUT4 MEF2 element is a MEF2A:MEF2D heterodimer, and in insulin
deficiency MEF2A falls, the heterodimer is lost and MEF2D alone does
not replace it. Check before relying on it.

Membership and binding are distinct here. MEF2A and MEF2D bind each
other directly through their MADS and MEF2 domains, one of each per
pair. SLC2A4RG then shares a promoter with the pair without a
reported contact to MEF2D. l07_slc2a4rg treats MEF2A alone with
SLC2A4RG as productive, and l12_mef2d treats MEF2D alone as occupying
without output. Add the pair as a third occupant that is productive
with SLC2A4RG, so either chain can limit it.

Pairing draws MEF2A from the l07_slc2a4rg capture and PIAS2, and
MEF2D from its unproductive occupancy and PGC-1 alpha. Compare GLUT4
message as MEF2A falls at fixed MEF2D, and the reverse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l07_slc2a4rg import CooperativeCapture, Slc2a4Output, gef, mef2a, message, site
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mef2d import factor
from runs.nuclear_inventory import cell, nucleus


class MefPairing(TransContact):
    source = (
        "Mora and Pessin 2000, qualitative. No affinity was taken "
        "from it. Assumed on the illustrative U, T scale: reversible "
        "1/(U T) pairing with 2 T residence, one MEF2A unit and one "
        "MEF2D binding unit per pair. Homodimers stay inside the two "
        "existing unit pools and are not resolved."
    )


class PairCapture(CooperativeCapture):
    source = (
        "Assumed: the pair with SLC2A4RG occupies the element with "
        "the same 1 T unit-input capture and 2 T residence as MEF2A "
        "in l07_slc2a4rg. That SLC2A4RG cooperates with the pair "
        "through its MEF2A chain is an inference, not a measurement."
    )


class PairOutput(Slc2a4Output):
    source = (
        "Treat the pair-occupied weight as productive, as "
        "l07_slc2a4rg does for MEF2A. Equal Pol II weight assumed."
    )


pair = cell.stock(nucleus, "mef2a_mef2d_pair", U)
occupied = cell.stock(nucleus, "pair_coactivated_slc2a4_promoter", U)
parts: tuple[Component, ...] = (
    MefPairing(receptor=mef2a, sites=factor, occupied=pair).named("l12_mef2a_mef2d_pairing"),
    Access(pool=pair).named("l12_mef2a_mef2d_pair_access"),
    PairCapture(factor=gef, partner=pair, available=site,
                occupied=occupied).named("l12_mef2a_mef2d_capture"),
    PairOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l12_mef2a_mef2d_output"),
)
# Pair and occupied each count one MEF2A unit and one MEF2D binding unit.
# Occupied also counts one SLC2A4RG and one promoter. One GLUT4 message,
# decay and translation owner in l07_slc2a4rg. The 0.05/T free MEF2D loss
# in l12_mef2d does not act on paired MEF2D.
start: dict[Stock, Quantity] = {pair: 0 * U, occupied: 0 * U}
