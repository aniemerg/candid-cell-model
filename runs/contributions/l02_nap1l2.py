"""Q9ULW6. NAP1L2 brings SIRT1 to the SP7 promoter and removes
H3K14 acetylation.

PMID 35032339 (Hu 2022, human and mouse bone marrow mesenchymal stem
cells, aging mice): NAP1L2 rises in senescent cells, acts as a
histone chaperone and recruits SIRT1 to the promoters of Runx2, Sp7
and Bglap, where SIRT1 removes H3K14ac. Osteogenic differentiation
is suppressed. The abstract gives no rates or occupancies. The
histone chaperone role itself is by similarity and no histone
client is assigned, so none is modeled.

A supplied nuclear NAP1L2 cohort reversibly takes one SIRT1 from the
pool shared with H4K16 erasure and the clock. The pair occupies an
accessible SP7 promoter site of l05_sp7, which DLX5 then cannot use,
so SP7 message, the RUNX2:SP7 pair and UCMA output fall. While on
the promoter the retained SIRT1 removes H3K14 acetyl marks from the
shared pool of l05_pcaf989 with one nuclear NAD+ each, releasing
nicotinamide and O-acetyl-ADP-ribose. The MORF reader of l07_kat6b
and the H3K14 writers see the change. Compare SP7 message, free
SIRT1, H3K14ac and nuclear NAD+ at matched DLX5 as NAP1L2 varies.

Assumed: exclusion of DLX5 from a docked site stands for the lost
acetylation-dependent competence, because the cell has no
per-promoter H3K14 pool. The shared H3K14 pool is an accessibility
proxy without locus specificity. Runx2 and Bglap promoters are not
included. Conditional on a supplied NAP1L2 cohort and an SP7 site
cohort. Supply is zero by default. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_pcaf989 import h3, h3ac
from runs.contributions.l05_sp7 import sites
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sirt1 import H4K16Turnover, acetyl_adpr, nad, nicotinamide, sirt1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SirtRecruitment(BAF45Binding):
    source = "PMID 35032339. Assume one SIRT1 per NAP1L2, 1/(U T) association and 2 T residence."


class OsteoPromoterHold(PromoterBinding):
    source = (
        "PMID 35032339. Borrow the DLX5 site capture 1/(U T) and 2 T "
        "residence of l05_sp7, one pair per effective footprint."
    )


class PromoterDeacetylation(H4K16Turnover):
    source = (
        "PMID 35032339 names H3K14ac. Borrow the l07_sirt1 0.5/(U2 T) "
        "mass-action coefficient and NAD+ stoichiometry for H4K16. Only "
        "promoter-bound enzyme acts here and it is retained. Water "
        "buffered."
    )


nap1l2, pair, docked = states = tuple(cell.stock(nucleus, name, U) for name in (
    "nuclear_nap1l2", "nap1l2_sirt1", "sp7_site_nap1l2_sirt1",
))
parts: tuple[Component, ...] = (
    synthesis(nap1l2, 0 * U / T, source="Optional senescence-associated NAP1L2 cohort."),
    degradation(nap1l2, 0.1 / T, source="Assume a 10 T lifetime for the free form."),
    RemodelerAccess(pool=nap1l2).named("l02b_nuclear_nap1l2_access"),
    RemodelerAccess(pool=pair).named("l02b_nap1l2_sirt1_access"),
    SirtRecruitment(scaffold=nap1l2, partner=sirt1,
                    assembled=pair).named("l02b_nap1l2_sirt1_recruitment"),
    OsteoPromoterHold(free=pair, vacant=sites["sp7"], bound=docked, opened=ac.opened,
                      closed=ac.closed).named("l02b_nap1l2_sp7_promoter_hold"),
    PromoterDeacetylation(enzyme=docked, modified=h3ac, available=h3, cofactor=nad,
                          released=nicotinamide,
                          acetyl_product=acetyl_adpr).named("l02b_nap1l2_h3k14_erasure"),
)
# Pair holds one NAP1L2 and one SIRT1. Docked adds one SP7 promoter
# footprint. Each erased mark spends one NAD+ and returns one free
# H3K14 site.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
