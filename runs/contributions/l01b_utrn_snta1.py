"""UPB-P46939-Q13424. Alpha1-syntrophin keeps utrophin at the cortex.

PMID 10995443 (Adams et al. 2000, J Cell Biol; alpha-syntrophin
knockout mice): without alpha-syntrophin the neuromuscular junction
has no detectable postsynaptic utrophin and nNOS leaves the muscle
membrane, while other syntrophins remain. So alpha-syntrophin is
needed to keep utrophin in place. Borrowed from mouse muscle and
applied to the cortical utrophin cohort of l01_utrophin. The queue
record PMIDs map utrophin C-terminal modules (PMID 10767429 and
neighbors) and are not used for rates. No affinity is taken.

One SNTA1 docks directly on an actin-bound utrophin span, as
l01_dmd_snta1 does for dystrophin. A span carrying SNTA1 cannot
uncover, so utrophin and its fourteen masked ACTB stay on the cortex
longer and total attached utrophin rises with SNTA1, the direction
reported. The syntrophin comes from the pool the dystrophin, DTNA and
DTNB routes share, and the span from the one beta2-syntrophin, DTNB
and TAPP2 use, so each of those sees less of its partner.

Assumed: one direct site per span, used only on spans without DTNB
or SNTB2, the l02_dgc_dtna 1 T unit encounter and 10 T residence, and
no nNOS or channel recruitment by the docked PDZ domain. Hepatocyte
UTRN near 77300 copies per cell (PMID 35579278) and half-lives of
48.26 and 50.953 h (PMID 29449567) are whole-cell values and set no
amount or loss here. Count the docked state once toward SNTA1 and
toward the UTRN and ACTB already counted by its span.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_dmd_snta1 import SyntrophinSite, snta
from runs.contributions.l01_utrophin import spans
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UtrophinSyntrophinSite(SyntrophinSite):
    source = (
        "PMID 10995443 direction. Rates assumed: 1/(U T) encounter at "
        "unit partners and 0.1/T release, the l02_dgc_dtna syntrophin "
        "values. The span is retained while SNTA1 is docked."
    )


docked = cell.stock(cytosol, "utrn_actb14_snta1", U)
# Spans and SNTA1 keep the policies in l12_plekha2 and l01_dmd_snta1.
parts: tuple[Component, ...] = (
    UtrophinSyntrophinSite(available=spans, partner=snta,
                           filled=docked).named("l01b_utrn_snta1_direct_site"),
)
# Compare attached utrophin (spans and every span-derived state) and
# SNTA1 on the dystrophin anchor across SNTA1 at fixed utrophin.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {docked: 0 * U}
