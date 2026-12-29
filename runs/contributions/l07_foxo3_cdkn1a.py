"""Nuclear FOXO3 alone occupies the CDKN1A promoter.

R-HSA-9617840 lists FOXO1, FOXO3 and FOXO4 as alternatives. PMID
23918930 (mice reporting the endogenous p21 promoter, short
fasting) found p21 induced about 7-fold in liver, independent of
p53 and dependent on FOXO1, with FOXO1 on the endogenous promoter
in fasted but not fed liver. PMID 15084259 has FoxO binding as the
anchor for activated Smads on the same promoter.

FOXO1 has no stock and FOXO4 only a JNK-marked nuclear form, so
nuclear FOXO3 stands for the family, a borrowed assignment. Its
YWHAZ export in l04_foxo3 is the fed, PI3K-dependent input that
keeps it off the promoter. The 7-fold mouse figure is context
only and sets no rate here.

FOXO3 alone takes the shared conditional CDKN1A slot and is
productive at the existing p21 template weight. Assume it leaves
four times faster than the FOXO3:SMAD3:SMAD4 complex of
l07_foxo3_smad3, 0.5 T against 2 T residence, as a replaceable
form of cooperative binding. No measured ratio was found. The slot
is an allocation limit shared with p53 and TAp63, without claiming
steric overlap.

Compare FOXO3 nuclear and exported at matched p53. Follow the
existing p21 message and protein, and the FOXO3 left for catalase,
CAV1 and the SMAD contact. One FOXO3 per occupied template,
returned intact. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_noc2l as p, transcription as tx
from runs.contributions.l04_foxo3 import foxo3
from runs.nuclear_inventory import cell, nucleus


class FoxoSite(p.P21Site):
    source = (
        "PMID 23918930 for fasting-dependent occupancy. Borrow open-dependent "
        "1/(U T) binding. Assume 0.5 T residence without SMADs."
    )


class FoxoOutput(p.P21Output):
    source = "PMID 23918930 for direction. One mature CDKN1A RNA per allocated completion."


alone = cell.stock(nucleus, "cdkn1a_foxo3", U)
# Free FOXO3 and the vacant slot keep their one policy each, in l01_pax7
# and l07_taf3_reader. The occupied state is drawn only by its own release.
parts: tuple[Component, ...] = (
    FoxoSite(free=foxo3, vacant=p.vacant, bound=alone, opened=ac.opened, closed=ac.closed,
             release=2 / T).named("l07_cdkn1a_foxo3_contact"),
    FoxoOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=alone, message=p.message).named("l07_cdkn1a_foxo3_output"),
)
start: dict[Stock, Quantity] = {alone: 0 * U}
