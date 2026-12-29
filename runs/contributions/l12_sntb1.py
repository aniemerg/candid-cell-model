"""Q13884. Beta-1 syntrophin takes the same dystrophin site as SNTA1.

The limiting site this question asks for is the dystrophin C-terminus.
PMID 7844150 (Ahn and Kunkel, J Cell Biol 1995;128:363-371, in vitro
transcription and translation with immunoprecipitation under varied
salt and detergent) shows that human beta-1 syntrophin binds the
COOH-terminus of dystrophin, that the 53 amino acids encoded by the
alternatively spliced exon 74 are necessary and sufficient for the
interaction, that a 37 kDa C-terminal fragment of beta-1 syntrophin is
sufficient on its side, and that utrophin binds it too. The authors note
the binding region is conserved among the three syntrophin homologues
but ran no competition experiment. The entry's other reference, PMID
9482110, concerns an HTLV-1 protein binding PDZ domains and is left out
of scope.

What this adds. l01_dmd_snta1 already puts one effective dystrophin site
on the DTNA-positive laminin-211 cohort of l02_dgc_dtna and fills it, and
the second DTNA site, with alpha-1 syntrophin on the strength of PMID
7890602. The same conserved region takes beta-1 syntrophin, so this
module lets SNTB1 occupy that dystrophin site, reusing the SyntrophinSite
reaction unchanged and taking the vacant-site cohort from the same
scaffold. Competition between the two syntrophins is the inference here,
drawn from their binding the same conserved region, not a measurement;
the source did not test it, and that is why the site, not either
syntrophin, is named as the limiting element.

What changes. Every scaffold unit that beta-1 syntrophin occupies is one
fewer for the SNTA1 route of l01_dmd_snta1, so fewer
dgc_lm211_dtna_dmd_site_snta1 and fewer double-occupied forms arise, and
since both sites there must empty before DTNA leaves, the release of the
core slows as SNTB1 rises. The scaffold is also the stock l02_dgc_dtna
fills at its own DTNA site, so that route sees the same competition.

Values. Measured in the source: the binding, the exon 74 requirement, the
sufficient C-terminal fragment and the conservation of the region. Not in
it: any affinity, rate, stoichiometry, competition or tissue. Borrowed:
the SyntrophinSite 1/(U T) encounter and 10 T residence, which l01_dmd_snta1
took from l02_dgc_dtna, kept unchanged so the two syntrophins contend on
one scale, which also means no affinity difference between them is
asserted. Assumed: one beta-1 syntrophin per dystrophin site, exclusive
occupancy of that site, and an effective SNTB1 supply off by default with
a 20 T free lifetime, since no Translation in this cell makes SNTB1. The
hepatocyte half-lives of 66.563 and 70.292 h for Q13884 (PMID 29449567
Data 2 row 4516) are not converted: there is no hours-to-T mapping here,
they are gene-level liver figures rather than a muscle or junction
measurement, and bound syntrophin is protected in this module anyway.
Utrophin, the second partner in the source, is left out: this cell has no
utrophin stock, unknown and not zero. The focal adhesion localisation in
the entry is a high-throughput annotation and is not modelled.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_dmd_snta1 import SyntrophinSite
from runs.contributions.l02_dgc_dtna import scaffold
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaOneSite(SyntrophinSite):
    source = (
        "PMID 7844150: beta-1 syntrophin binds the dystrophin "
        "COOH-terminus, exon 74 necessary and sufficient, region "
        "conserved among the three syntrophins. Direction only; no "
        "rate or affinity is given and competition was not tested. "
        "Keep the SyntrophinSite 1/(U T) encounter and 10 T residence "
        "of l01_dmd_snta1, so the two syntrophins contend for the same "
        "site on one scale with no asserted affinity difference."
    )


free = cell.stock(cytosol, "available_sntb1", U)
filled = cell.stock(cytosol, "dgc_lm211_dtna_dmd_site_sntb1", U)
parts: tuple[Component, ...] = (
    BetaOneSite(available=scaffold, partner=free, filled=filled).named("l12_sntb1_dmd_site"),
    Access(pool=free).named("l12_available_sntb1_access"),
    Access(pool=filled).named("l12_sntb1_dmd_site_access"),
    synthesis(free, 0 * U / T, source=(
        "Optional SNTB1 cohort, off by default. No Translation in this cell "
        "makes SNTB1 and the sarcolemmal amount is unknown, not zero."
    )),
    degradation(free, 0.05 / T, source=(
        "Assume a 20 T free lifetime, the convention for the other unsupplied "
        "cohorts here. Site-bound syntrophin is protected. The hepatocyte "
        "half-lives of PMID 29449567 are not converted to T."
    )),
)
# The DGC scaffold keeps its one policy, the share inside l02_dgc_dtna,
# and the SNTA1 states keep theirs in l01_dmd_snta1. The filled form
# retains one each of the DAG1 pair, laminin, dystrophin and DTNA, as the
# SNTA1 forms there do, plus one SNTB1.
# Compare SNTA1-occupied sites, double occupancy and DTNA release across
# the SNTB1 cohort at fixed SNTA1 and scaffold.
start: dict[Stock, Quantity] = {free: 0 * U, filled: 0 * U}
