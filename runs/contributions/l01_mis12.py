"""PMC5101189. Human MIS12C architecture supports paired
MIS12:PMF1 and DSN1:NSL1 heads. ZWINT arrives with KNL1 via
l12_knl1 on the existing KMN branch. No binary MIS12:ZWINT
interaction is required. Supply folded chains after envelope
breakdown instead of vacant MIS12C or preloaded sites. The PMF1
allotment excludes the nuclear transcription pool of l07_pmf1.

At matched NDC80 and ZWINT vary MIS12. Compare KNL1C capture
and spare NDC80 for CENP-T. Every vacant or engaged tetramer
retains one chain of each kind throughout the mitotic pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_bbs5 import BbsAddition
from runs.contributions.l01_nuf2 import mis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MisTetradAssembly(BbsAddition):
    source = (
        "Treat two head contacts as assembly intermediates without "
        "assuming isolated dimer stability in vivo. Use the same "
        "irreversible 1/(U T) assembly scale as the NDC80 cohort. "
        "Centromere presentation is permissive in this pulse."
    )


chain, partner, dsn, nsl, first, second = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mitotic_mis12_chain", "mitotic_pmf1", "mitotic_dsn1", "mitotic_nsl1",
    "mis12_pmf1_head", "dsn1_nsl1_head",
))
parts: tuple[Component, ...] = (
    MisTetradAssembly(precursor=chain, incoming=partner, product=first).named("mis12_pmf1_join"),
    MisTetradAssembly(precursor=dsn, incoming=nsl, product=second).named("dsn1_nsl1_join"),
    MisTetradAssembly(precursor=first, incoming=second, product=mis).named("mis12_complex_join"),
    # Direct pairing shares both chains with the l02_sugt1_mis12 chaperone and SCF routes.
    Access(pool=dsn).named("mitotic_dsn1_access"),
    Access(pool=nsl).named("mitotic_nsl1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
