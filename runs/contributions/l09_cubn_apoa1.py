"""R-HSA-264834. Cubam takes up apoA-I and HDL, which ends their acceptor life.

PMID 10371504 (Kozyraki et al. 1999, abstract read): apoA-I was isolated on
a cubilin affinity column, surface plasmon resonance showed high-affinity
binding of apoA-I and of HDL to cubilin, cubilin-expressing yolk sac cells
took up iodinated HDL in a way that antibodies against either apoA-I or
cubilin blocked, and people with functional cubilin deficiency lose apoA-I
in the urine. So cubilin is a receptor in epithelial apoA-I and HDL
handling.

The cell had the Cubam receptor of l06_cubam carrying two cargoes through
the same chain, GC with 25-hydroxyvitamin D (l09_cubam_gc) and filtered
albumin (l10_cubn_alb), and it had an offered HDL pool (l08_ildr1) that
ABCG1, ABCG4 and ABCA5 read as an acceptor for cholesterol efflux without
ever consuming it. HDL had no end.

This adds the third cargo on the existing chain: apical Cubam binds one
HDL particle, recruits one megalin, takes a coated pit, and delivers it to
the lysosome, returning Cubam and megalin to their own recycling routes and
the pit to l06_cubam before delivery.

How the amount available to the next consumer changes. Two things compete.
On the receptor side, every particle bound holds one Cubam, one megalin
and one pit away from vitamin D and albumin uptake, so those fall while an
HDL load lasts. On the cargo side, taking particles out of the offered
pool is the first consumption of it: ABCG1, ABCG4 and ABCA5 have fewer
acceptors, so cholesterol efflux slows and exposed sterol returns to the
membrane instead. Released partners are the two receptors and the pit; the
particle itself ends in the lysosome, where nothing yet digests it, so
that pool only fills.

Scenario note: this cell holds one extracellular pool, so the offered HDL
that a macrophage effluxes to and the filtered apoA-I that a proximal
tubule takes up are the same stock here. Filtration is not represented and
neither are the two cell types; treat a run with both routes active as the
comparison the receptor competition is for, not as one tissue.

Cubam, megalin and HDL all need a pulse that is zero by default, so the
default cell is unchanged. Supply HDL and compare delivered vitamin D,
albumin uptake and ABCG1 efflux. Count one particle per complex, and each
complex once in the Cubam and megalin totals. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_cubam as cub, l11_lrp2 as meg
from runs.contributions.l08_ildr1 import hdl
from runs.contributions.l09_cubam_gc import RenalCarriage, lysosome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApoCarriage(RenalCarriage):
    source = (
        "PMID 10371504 for the receptor, the uptake and its dependence on "
        "both partners; the paper reports high affinity without a constant "
        "this cell could use. Borrow the l09_cubam_gc values unchanged, "
        "1/(U T) encounters, 0.5/T escape and 1/T transit, as l10_cubn_alb "
        "does for albumin, so the three cargoes differ only in supply. One "
        "particle per Cubam unit: the number of apoA-I molecules on a "
        "particle and the multiple cubilin binding sites are not resolved, "
        "and neither is any return of intact particles to the surface."
    )


loaded, joint, coated, inside = states = tuple(cell.stock(cytosol, key, U) for key in (
    "cubam_hdl", "lrp2_cubam_hdl", "pit_lrp2_cubam_hdl", "endosomal_hdl",
))
lumen = cell.stock(lysosome, "lysosomal_hdl", U)
parts: tuple[Component, ...] = (
    ApoCarriage(receptor=cub.surface, cargo=hdl, loaded=loaded, partner=meg.surface, joint=joint,
                coated=coated, pit=cub.pit, cub_return=cub.internal, meg_return=meg.returning,
                inside=inside, lumen=lumen).named("l09_cubam_hdl_carriage"),
    Access(pool=loaded).named("l09_cubam_hdl_access"),
    Access(pool=joint).named("l09_lrp2_cubam_hdl_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, lumen)}
