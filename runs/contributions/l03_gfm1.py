"""Q96RP9 PMID 19716793 distinguishes human EF-G1mt translocation
from EF-G2mt recycling. Use a terminal elongation tracer with a
peptidyl-tRNA-Arg in the A site and an already deacylated tRNA in
the P site. Match the existing GFM2 tracer without assigning a native
gene. Follow a canonical stop recognized by MTRF1L (UniProt Q9UGC7).

R-HSA-5419260 GFM1:GDP, the product of R-HSA-5419261. The factor
leaves the ribosome still holding GDP. It used to return free with
its GDP released in the same step, so matrix GDP could never hold
it back. Now it leaves as GFM1:GDP and must release the nucleotide
before it can take GTP and engage the next ribosome. Free factor
also rebinds matrix GDP. No exchange factor is known for EF-G, so
release is spontaneous. A rise in matrix GDP, shared with MTO1,
GUF1, MTIF2 and GFM2, then sequesters GFM1 and slows the last
translocation. Matrix GDP starts empty, so the resting cell is
unchanged. Implemented, not executed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_gfm2 import post
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LastTranslocation(Component):
    source = (
        "R-HSA-5419261 and R-HSA-5419279. One GTP per codon advance. Assume paired exit of E-site RNA and GFM1:GDP, "
        "then factor-catalyzed peptide hydrolysis. Buffer water and "
        "protons. Match unit 1 T waits to subsequent GFM2 recycling."
    )
    elongator: Stock = reads_amount(U)
    shifted: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    terminator: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    previous: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    departed: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    advance = parameter(1 / (U * U * T), nonnegative=True)
    # Assumed. GDP leaves free GFM1:GDP with a mean 0.5 T, the wait
    # used for each ribosomal step here, and rebinds at 2/(U T). The
    # unit half point equals the GTP scale: equal affinity for both
    # nucleotides is assumed, not measured for the human factor.
    # This adds 0.5 T to each factor cycle.
    unloading = parameter(2 / T, nonnegative=True)
    rebinding = parameter(2 / (U * T), nonnegative=True)
    # R-HSA-5419264 PMID 17803939. Select canonical MTRF1L,
    # leaving ICT1 for the distinct nonstop pathway. Split the unit
    # 1 T wait equally between recognition and hydrolysis.
    recognition = parameter(2 / (U * T), nonnegative=True)
    hydrolysis = parameter(2 / T, nonnegative=True)
    # Split the original 1 T interval evenly at the shifted 55S.
    turnover = parameter(2 / T, nonnegative=True)
    departure = parameter(2 / T, nonnegative=True)
    recruit = cycle(
        rate=advance * elongator * before * gtp,
        per_cycle=[move(1, before, engaged), spend(1, elongator), spend(1, gtp)],
        publish_extent=True,
    )
    translocate = cycle(
        rate=turnover * engaged,
        per_cycle=[move(1, engaged, shifted), form(1, pi)],
        publish_extent=True,
    )
    exit_site = cycle(
        rate=departure * shifted,
        per_cycle=[move(1, shifted, after), form(1, departed), form(1, previous)],
        publish_extent=True,
    )
    unload = cycle(
        rate=unloading * departed,
        per_cycle=[spend(1, departed), form(1, elongator), form(1, gdp)], publish_extent=True,
    )
    rebind = cycle(
        rate=rebinding * elongator * gdp,
        per_cycle=[spend(1, elongator), spend(1, gdp), form(1, departed)], publish_extent=True,
    )
    bind_stop = cycle(
        rate=recognition * terminator * after,
        per_cycle=[spend(1, terminator), move(1, after, recognized)], publish_extent=True,
    )
    terminate = cycle(
        rate=hydrolysis * recognized,
        per_cycle=[move(1, recognized, post), form(1, chain), form(1, terminator)], publish_extent=True,
    )


active, release, before, after, previous, chain = (
    cell.stock(matrix, name, U) for name in (
        "active_gfm1", "active_mtrf1l", "pretranslocation_55s_terminal_arg",
        "stop_55s_peptidyl_arg", "released_mito_e_site_trna", "completed_mito_chain_terminal_arg",
    )
)
recognized = cell.stock(matrix, "mtrf1l_bound_stop_55s", U)
bound = cell.stock(matrix, "gfm1_gtp_pretranslocation_55s", U)
shifted = cell.stock(matrix, "gfm1_gdp_stop_55s_e_site_occupied", U)
# Free GFM1:GDP, off the ribosome. Not retired while GDP-bound, like
# the ribosome-bound forms. Under sustained high GDP this understates
# loss. Replaceable.
departed = cell.stock(matrix, "free_gfm1_gdp", U)
route = LastTranslocation(engaged=bound, shifted=shifted, elongator=active, terminator=release,
                          before=before, after=after, recognized=recognized,
                          previous=previous, post=post, chain=chain, gtp=gtp, gdp=gdp, pi=phosphate,
                          departed=departed)
# Niu PMID 35579278 EV2 Tab3 row 8341 hepatocyte median 178000
# copies/cell (n=3), unknown active fraction, ploidy and scale.
# Mathieson PMID 29449567 Data 2 row 1770 mean 44.117 and
# 45.251 h in nondividing hepatocytes, local proxy 10 min/T.
loss = 0.693147 / (44.684 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("gfm1_free_access"),
    synthesis(active, loss * (1 * U), source="Balance free GFM1 at unit stock."),
    degradation(active, loss, source="Hepatocyte half-life proxy, protected while bound."),
    *(p for e in (release,) for p in (
        synthesis(e, 0.1 * U / T, source="Assume unit active delivery."),
        degradation(e, 0.1 / T, source="Borrow GFM2 10 T lifetime."),
    )),
)
# Pi production minus net GDP release counts shifted 55S unavailable to MTRF1L
# plus free GFM1:GDP made by translocation.
# Move the GFM2 pulse upstream to before. Chains count free and MRRF-bound post particles
# plus cumulative splitting. Only splitting releases the Arg tRNA.
start: dict[Stock, Quantity] = {
    recognized: 0 * U, departed: 0 * U,
    shifted: 0 * U, bound: 0 * U, active: 1 * U, release: 1 * U, before: 0 * U, after: 0 * U, previous: 0 * U, chain: 0 * U,
}


# GFM1 (UniProt Q96RP9, RHEA:19669) supplies the matrix pool read by LastTranslocation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GFM1", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
