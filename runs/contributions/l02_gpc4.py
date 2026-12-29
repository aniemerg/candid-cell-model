"""O75487. Raft GPC4 collects secreted WNT3A and passes it to LRP6.

PMID 22302992 (Sakane 2012, cultured cells): GPC4 binds Wnt3a and
Wnt5a and colocalizes with them at the surface. It sits in raft and
non-raft membrane, LRP6 in rafts and Ror2 outside them. More GPC4
raises Wnt3a beta-catenin signaling and Wnt5a beta-catenin-independent
signaling, knockdown lowers both, and a mutant confined to non-raft
membrane inhibits the beta-catenin branch. The authors propose that
GPC4 concentrates each Wnt near its receptor. No affinities or rates.
PMID 10585884: GPC4 is a surface heparan sulfate proteoglycan on
human bone marrow cells. The packet's Wnt reference (PMID 29276006)
is a human genetics report with no mechanism.

Partner recruited and released. A supplied raft GPC4 cohort
reversibly takes WNT3A from the secreted pool of l03_porcn, in
competition with GPC3 retention, NOTUM, SFRP1, FZD5 and direct
receptor capture. The loaded glypican hands its Wnt to free LRP6,
forming the engaged receptor of l03_lgr6, and returns empty. The
second signaling step is everything that reads that engaged
receptor: LRP6 priming kinases, DVL3 recruitment and RNF43 marking.
Compare engaged receptor and remaining secreted WNT3A at matched
secretion as GPC4 varies, against the retention-only GPC3 case.

Assumed: handoff instead of a persistent ternary complex, and a
handoff coefficient twice basal capture to stand for local
concentration. The non-raft Wnt5a and Ror2 branch is not
represented. Like GPC3, bound Wnt is taken to be outside the soluble
NOTUM substrate pool. Supply is zero by default. Implemented without
execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dkk1 import receptor as lrp6
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l03_porcn import outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RaftWntPresentation(Component):
    source = (
        "PMID 22302992. Borrow the GPC3 1/(U T) capture and 1 T "
        "residence for Wnt3a. Handoff at 2/(U T) is assumed, twice the "
        "basal LRP6 capture of l03_lgr6, as its occupied LGR6 doubles "
        "capture. One Wnt per glypican and per receptor. The glypican "
        "is retained."
    )
    sites: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    coreceptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    handoff = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * sites * ligand,
                 per_cycle=[move(1, sites, occupied), spend(1, ligand)], publish_extent=True)
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, sites), form(1, ligand)])
    present = cycle(rate=handoff * occupied * coreceptor,
                    per_cycle=[move(1, occupied, sites), move(1, coreceptor, engaged)],
                    publish_extent=True)


gpc4, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "raft_surface_gpc4", "raft_gpc4_wnt3a",
))
parts: tuple[Component, ...] = (
    synthesis(gpc4, 0 * U / T, source="Optional raft GPC4 cohort. Abundance not supplied."),
    degradation(gpc4, 0.1 / T, source="Borrow the 10 T surface lifetime used for FZD5."),
    Access(pool=gpc4).named("l02b_raft_gpc4_access"),
    Access(pool=loaded).named("l02b_raft_gpc4_wnt3a_access"),
    RaftWntPresentation(sites=gpc4, ligand=outside, occupied=loaded, coreceptor=lrp6,
                        engaged=engaged).named("l02b_gpc4_wnt3a_presentation"),
)
# Add loaded to the secreted acylated ligand balance and both states
# to GPC4 totals. Each handoff adds one engaged receptor holding one
# LRP6 and one WNT3A.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
