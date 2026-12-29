"""Activity-dependent Thr308 phosphorylation of site-bound MeCP2.

Reactome R-HSA-8986937 (release 99, nucleoplasm): MECP2 + ATP ->
p-T308-MECP2 + ADP, with active PRKACA and active CaMK IV named as
catalysts. Ebert et al. 2013 (Nature 499:341, PMID 23770587),
neurons: Thr308 phosphorylation follows neuronal activity and
blocks MeCP2 binding to the NCoR/SMRT corepressor. Reactome notes
that only PKA C-alpha was tested directly. No rate, stoichiometry of
modification or phosphatase is taken from the paper.

Model. Both kinases already exist as active cytosolic pools: PKA
C-alpha behind cAMP gating (l03_pkig) and CaMKIV behind calcium and
CaMKK2 (l01_camk4). Assume active catalytic units reach the nucleus
quickly, as l10_pgc1a assumes for AMPK and adenylates. They act on
MeCP2 held at the methylated BDNF promoter and at maintained CpGs
(l07_mecp2), one cytosolic-pool ATP to ADP per transfer, and are
retained. The marked reader stays on its site with the unmodified
residence. On leaving it enters a free marked pool that does not
rebind until reset. A first-order reset returns each marked form to
its unmodified pool with one free phosphate.

What distinguishes the changed form. Only unmodified site-bound
MeCP2 can capture SMRT-HDAC3 (l04_mecp2_ncor). Under a calcium or
cAMP pulse fewer corepressor units are held: more stay free for the
RARB2, NR3C1 and SLC2A4 routes, MeCP2 residence shortens toward its
unassisted value, and more BDNF promoter is free to template
message. Sum unmodified + marked, free and bound, for MeCP2.

Assumed. Equal per-kinase scale. The CaMKIV term rests on the
Reactome assignment. The 0.25/T reset lumps an unidentified
phosphatase and its abundance. Free MeCP2 is not marked directly,
and no rebinding of the free marked form undercounts marked
occupancy. Whether Thr308 affects SIN3A docking (l07_mecp2_sin3a,
l04_mecp2_sin3a_cpg) is unknown. Those docks read only the
unmodified form here, which is not evidence of an effect. With both
kinases inactive by default the route is silent. No tested behavior
is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_mecp2 as m
from runs.contributions.l01_camk4 import kinase as camk4
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l07_dnmt1 import full
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class ThreonineTransfer(Component):
    source = (
        "R-HSA-8986937, PMID 23770587. Either active kinase, site-bound "
        "MeCP2 and ATP drive the transfer. Borrow the 0.25/(U² T) PKA "
        "substrate scale of l03_pkig for both. Kinases are retained."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    by_first = parameter(0.25 / (U * U * T), nonnegative=True)
    by_second = parameter(0.25 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(
        rate=(by_first * first + by_second * second) * reader * atp,
        per_cycle=[move(1, reader, marked), move(1, atp, adp)], publish_extent=True,
    )


class MarkedDeparture(Component):
    source = (
        "Assume the mark leaves DNA binding unchanged and keep the "
        "l07_mecp2 2 T residence. The site returns to its pool and "
        "the marked reader to the free marked pool."
    )
    marked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    leave = cycle(rate=release * marked,
                  per_cycle=[spend(1, marked), form(1, site), form(1, mobile)])


class MarkReset(Component):
    source = (
        "Assumed first-order removal at 0.25/T, a 4 T mark lifetime. It "
        "absorbs an unidentified phosphatase. One phosphate per reset."
    )
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    removal = parameter(0.25 / T, nonnegative=True)
    reset = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, plain), form(1, phosphate)], publish_extent=True)


at_bdnf, at_cpg, mobile = states = tuple(cell.stock(nucleus, key, U) for key in (
    "bdnf_mecp2_pt308", "other_cpg_mecp2_pt308", "free_mecp2_pt308",
))
parts: tuple[Component, ...] = (
    *(part for label, plain, marked, site in (
        ("bdnf", m.repressed, at_bdnf, m.promoter), ("cpg", m.occupied, at_cpg, full),
    ) for part in (
        ThreonineTransfer(first=pka, second=camk4, reader=plain, marked=marked,
                          atp=atp_c, adp=adp_c).named(f"l04_mecp2_t308_{label}_transfer"),
        MarkedDeparture(marked=marked, site=site, mobile=mobile).named(f"l04_mecp2_t308_{label}_departure"),
        MarkReset(marked=marked, plain=plain, phosphate=phosphate_c).named(f"l04_mecp2_t308_{label}_reset"),
        # Departure and reset both draw this marked site pool, owned here.
        RemodelerAccess(pool=marked).named(f"l04_mecp2_t308_{label}_access"),
    )),
    MarkReset(marked=mobile, plain=m.mecp2, phosphate=phosphate_c).named("l04_mecp2_t308_free_reset"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
