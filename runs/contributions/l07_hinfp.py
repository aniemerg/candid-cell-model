"""Q9BQA5. Cyclin E1-CDK2 couples an optional S phase H4 promoter
to the existing U7 cleavage, H4 translation and K20 deposition route.

PMID 14585971 and 17163457, human H4 promoter studies. Choose the
coactivating cell context. Transfer family-level activation to H4C1
as a representative copy. Model the final effective NPAT phosphorylation
on a primed cohort, with one ATP spent and one ADP returned via fast
nuclear exchange. Earlier modifications and phosphate removal lie
outside this short pulse. Retain NPAT in free or promoter-bound form.

At matched HINFP and primed NPAT, vary assembled CDK2. Count the site
in vacant, HINFP and ternary states. The increase in precursor plus
cleaved, cytosolic and inactive RNA equals transcription. Fragment
counts cleavage separately and cannot supply another H4 chain.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_cdk2 import active
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mitf_gsk import MitfKinase, atp_c, adp_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_lsm11 import precursor
from runs.nuclear_inventory import cell, nucleus


class NpatMark(MitfKinase):
    source = "Assume one final CDK2 transfer at 1/(U² T), borrowing the MITF marking scale."


class H4Contact(BAF45Binding):
    source = "Assume single-site recruitment at 1/(U T) and 2 T residence for each step."


class H4Precursor(MNTTemplate):
    source = "Borrow MNT Pol II weight for ternary occupancy only, ending at nuclear pre-RNA."


factor, primed, marked, occupied, ternary = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_hinfp", "primed_npat", "cdk2_marked_npat", "h4c1_hinfp", "h4c1_hinfp_npat",
))
site = cell.stock(nucleus, "vacant_h4c1", U)
parts: tuple[Component, ...] = (
    NpatMark(enzyme=active, before=primed, after=marked, atp=atp_c, adp=adp_c),
    H4Contact(scaffold=site, partner=factor, assembled=occupied).named("h4c1_hinfp_contact"),
    H4Contact(scaffold=occupied, partner=marked, assembled=ternary).named("h4c1_npat_contact"),
    RemodelerAccess(pool=occupied).named("h4c1_hinfp_access"),
    H4Precursor(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=ternary, message=precursor),
)
start: dict[Stock, Quantity] = {**{s: 0 * U for s in states}, site: 0.001 * U}
