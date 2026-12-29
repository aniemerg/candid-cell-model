"""Q7Z7B0 FILIP1. The second arm of the RhoD paper: FILIP1 binds a
filamin A dimer, and RhoD-GTP holds FILIP1.

PMID 23087206 (Gad et al. 2012, Mol Biol Cell; human cells) reports
that RhoD binds both WHAMM and the related filamin-A-binding protein
FILIP1, that WHAMM binds Arp2/3 while FILIP1 binds filamin A, and
concludes that RhoD coordinates Arp2/3-dependent and
filamin-A-dependent mechanisms to control the actin filament system,
adhesion and migration. UniProt adds that FILIP1 acts through a
filamin-A/F-actin axis. l02_rhod_whamm built the Arp2/3 arm from the
same paper and said plainly that the FILIP1 arm was left out for want
of a FILIP1 stock. This is that arm.

Coded here: one free FILIP1 takes one filamin A dimer from the
accessible pool l01_migfilin owns, and active endosomal RhoD-GTP of
l11_rhod holds free FILIP1 as it holds WHAMM.

What this connects: the two RhoD effectors now compete for one
GTP-loaded pool, so the paper's coordination is a quantity in this
cell rather than a sentence, and a FILIP1-held filamin dimer is not
available for the migfilin bridge to beta1-kindlin2 in l01_migfilin
or for the two-actin crosslink of l01_flna. The filamin pool was
spent by both of those with no allocation policy; one is added for
all three in its owner's file.

Assumed: one filamin dimer per FILIP1 and one FILIP1 per RhoD-GTP,
with the 1/(U T) encounter and 2 T residence l02_rhod_whamm borrows,
and GTP protected while held, as there too. No affinity or rate is in
the record, and the F-actin end of the axis is left to l01_flna, which
already crosslinks actin with the same dimers: FILIP1 is given no
actin contact of its own, since the paper reports it through filamin.
The neocortical migration role the lead describes is a tissue outcome
and is not modelled. Both inputs are conditional and absent by default.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_migfilin import filamin
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rhod import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RhodFilipPair(SkaPairing):
    source = (
        "PMID 23087206 RhoD binding FILIP1 in human cells. Assume one "
        "FILIP1 per RhoD-GTP with the 1/(U T) encounter and 2 T "
        "residence l02_rhod_whamm uses for the WHAMM arm, and the "
        "nucleotide protected while the pair holds. Uncalibrated."
    )


class FilaminContact(SkaPairing):
    source = (
        "PMID 23087206 FILIP1 binding filamin A, with the UniProt "
        "filamin-A/F-actin axis. Assume one accessible dimer per "
        "FILIP1 and the same borrowed encounter and residence. No "
        "affinity reported; the actin end stays with l01_flna."
    )


filip1, held, bound = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_filip1", "rhod_gtp_filip1", "filip1_flna_dimer",
))
parts: tuple[Component, ...] = (
    Access(pool=filip1).named("l02_available_filip1_access"),
    RhodFilipPair(first=loaded, second=filip1, pair=held).named("l02_rhod_filip1_hold"),
    FilaminContact(first=filip1, second=filamin, pair=bound).named("l02_filip1_flna_contact"),
    synthesis(filip1, 0 * U / T, source="Conditional cytoplasmic FILIP1 cohort. Assumed."),
    degradation(filip1, 0.05 / T, source="Assume a 20 T free lifetime. Not measured."),
)
# Held counts one RhoD with its GTP and one FILIP1; bound counts one
# FILIP1 and one filamin A dimer. Vary FILIP1 at matched WHAMM and
# compare Arp2/3 on sides, migfilin bridges and actin crosslinks.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
