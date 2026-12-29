"""UP-Q96E29. MTERF3 sits on the promoters and holds initiation down.

UniProt Q96E29 function: MTERF3 binds promoter DNA and regulates
initiation of transcription, with cis-regulatory region binding IDA
from PMID 17662942 and matrix localization IDA from PMID 27974379. That
paper reports MTERF3 as a negative regulator of mammalian
mitochondrial transcription, which is how the occupancy below is read;
the abstract was not re-read for this change.

l03_lsp and l03_hsp each keep one accessible promoter that free TFAM
binds before POLRMT and TFB2M arrive, and nothing competed for those
sites. Here free MTERF3 occupies either accessible promoter
reversibly, and an occupied promoter admits no TFAM, so initiation
waits.

Another component sees both strands answer to one factor. Less
light-strand initiation leaves more free TFAM, POLRMT and TFB2M, and
makes less of the Glu-ND6 transcript that l03_light_glu processes,
while less heavy-strand initiation makes less RNA19 for l03_rna19 and
the downstream mt-mRNAs. The two promoters compete for one MTERF3
pool, so the factor divides between them as their accessible sites do.

Limits. The repression is written as plain occlusion of the accessible
site, the simplest form the existing promoter ladder allows; MTERF3
binds a region near the promoters rather than the initiation site
itself, and nothing here distinguishes the two. No affinity or rate is
reported in what was read, so both are assumed. The factor starts at
zero, so the default cell initiates as before and a pulse is needed to
see repression. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_hsp import site as heavy
from runs.contributions.l03_lsp import site as light
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PromoterOcclusion(Component):
    source = (
        "PMID 17662942 for promoter binding and negative regulation; no "
        "constant is taken from it. Assume 1/(U T) association, the "
        "scale the promoter ladder uses for TFAM, and a 2 T stay, so a "
        "unit factor holds about two thirds of a site at rest. One "
        "MTERF3 per accessible promoter and no partial occupancy."
    )
    factor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    occlude = cycle(rate=binding * factor * site,
                    per_cycle=[move(1, site, occupied), spend(1, factor)], publish_extent=True)
    leave = cycle(rate=off * occupied,
                  per_cycle=[move(1, occupied, site), form(1, factor)], publish_extent=True)


factor = cell.stock(matrix, "free_mterf3", U)
light_bound, heavy_bound = (
    cell.stock(matrix, "mterf3_" + name, U) for name in ("lsp", "hsp1")
)
parts: tuple[Component, ...] = (
    PromoterOcclusion(factor=factor, site=light, occupied=light_bound).named("l03_mterf3_lsp_occlusion"),
    PromoterOcclusion(factor=factor, site=heavy, occupied=heavy_bound).named("l03_mterf3_hsp_occlusion"),
    Access(pool=factor).named("l03_free_mterf3_access"),
    Access(pool=light_bound).named("l03_mterf3_lsp_access"),
    Access(pool=heavy_bound).named("l03_mterf3_hsp_access"),
    synthesis(factor, 0 * U / T, source="Optional matrix MTERF3 pulse."),
    degradation(factor, 0.05 / T, source="Assume the 20 T lifetime of other matrix DNA-binding factors."),
)
# The accessible promoters keep their owners' policies in l03_lsp and
# l03_hsp, which this occlusion now also draws on. Illustrative: pulse
# MTERF3 and compare Glu-ND6 with RNA19 at fixed TFAM.
start: dict[Stock, Quantity] = {factor: 0 * U, light_bound: 0 * U, heavy_bound: 0 * U}
