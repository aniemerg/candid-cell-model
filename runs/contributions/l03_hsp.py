"""R-HSA-163310, Q00059. TFAM binds both mitochondrial promoters.
l03_lsp resolves the light-strand promoter only. Add the heavy-strand
promoter HSP1 as a second accessible site drawing on the same free
TFAM, POLRMT, TFB2M and TEFM, and let its transcript supply RNA19.

PMID 3594571 (Fisher 1987, human mitochondrial extract, in vitro)
footprints mtTF1 upstream of LSP and HSP. PMID 23012404 (Shi 2012,
recombinant human system) requires TFAM at LSP and HSP1 alike.
PMID 24435062 (Ngo 2014, crystal structures) places TFAM on HSP1
in the reverse orientation with the same U-turn. PMID 38937458
(Huh 2024, single molecule) reports less stable bending at HSP1.
None gives a rate in U or T. Borrow the LSP ladder with equal rates
as a comparison. Orientation and bending dynamics are not encoded.

Niu PMID 35579278 EV2 Tab3 row 5059, hepatocyte median 1.03e5 TFAM
copies per cell. Two promoters per genome hold a small fraction of
that, so the split between promoters matters only when free TFAM is
scarce. Mathieson PMID 29449567 Data 2 row 4836 half-life 229 to
233 h, no added loss here. LONP1 capture in l03_tfam owns turnover.
Implemented, not executed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_lsp import LightInitiation, factor
from runs.contributions.l03_prorp import rna19
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l03_slc25a36 import polrmt
from runs.contributions.l03_tfam import free
from runs.contributions.l03_tfb1m import minor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class HeavyElongation(Component):
    source = (
        "Q96QE5, PMC4357710 human in vitro elongation. Borrow l03_lsp "
        "unit TEFM engagement, 0.5/T early release without TEFM and "
        "2 T transit, all assumed. NC_012920.1 puts the ND1 end 3.7 kb "
        "from HSP1 against 2.8 kb from LSP to the ND6 end. Not rescaled. "
        "PMID 23562081 mouse knockout left rRNA unchanged, so bound "
        "MTERF1 does not stop this direction here. PMID 20550934 "
        "partial in vitro block is omitted. Lump the Val-16S and "
        "ND1-Ile cuts into delivery. Phe-12S-Val and genes past ND1 "
        "are not tracked. Release the polymerase at the ND1 end."
    )
    factor: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    assisted: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    stop = parameter(0.5 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    terminate = cycle(rate=stop * early,
                      per_cycle=[move(1, early, released), form(1, short)], publish_extent=True)
    engage = cycle(rate=binding * factor * early,
                   per_cycle=[move(1, early, assisted), spend(1, factor)])
    deliver = cycle(rate=transit * assisted,
                    per_cycle=[move(1, assisted, released), form(1, factor),
                               form(1, transcript)], publish_extent=True)


site, occupied, docked, closed, complexed, two, five, elongating, assisted, short = (
    cell.stock(matrix, name, U) for name in (
        "accessible_hsp1", "tfam_hsp1", "tfam_hsp1_polrmt", "tfam_hsp1_polrmt_tfb2m_closed",
        "tfam_hsp1_polrmt_tfb2m", "tfam_hsp1_polrmt_tfb2m_two_nt", "hsp1_polrmt_tfb2m_five_nt",
        "heavy_elongating_polrmt", "tefm_heavy_elongating_polrmt", "short_heavy_strand_rna",
    )
)
# Reuse the LSP ladder unchanged. Assume ATP at the first two HSP1
# positions as at LSP. An unassisted polymerase that completes the
# 2 T transit returns straight to free POLRMT with one RNA19, the
# same equal-hazard assumption l03_lsp makes without TEFM.
parts: tuple[Component, ...] = (
    LightInitiation(site=site, tfam=free, occupied=occupied, polymerase=polrmt, docked=docked,
                    opener=minor, closed=closed, complexed=complexed, atp=atp_m, two=two,
                    five=five, diphosphate=ppi, elongating=elongating, late=polrmt,
                    transcript=rna19).named("l03b_hsp_initiation"),
    HeavyElongation(factor=factor, early=elongating, assisted=assisted, released=polrmt,
                    short=short, transcript=rna19).named("l03b_hsp_elongation"),
    Access(pool=occupied).named("l03b_tfam_hsp_access"),
    # TFAM binding here and MTERF3 occlusion in l03_mterf3 both draw on
    # the accessible promoter.
    Access(pool=site).named("accessible_hsp1_access"),
    Access(pool=docked).named("l03b_hsp_opening_access"),
    Access(pool=closed).named("l03b_hsp_tfb2m_access"),
    Access(pool=elongating).named("l03b_heavy_polrmt_access"),
)
# One accessible HSP1 per accessible LSP and MTERF1 site, as on one
# genome. Free TFAM, POLRMT, TFB2M and TEFM keep their owners'
# policies. Site total is site, occupied, docked, closed, complexed
# and two, each of the last five holding one TFAM. RNA19 enters the
# PRORP first cut in l03_rna19, then FASTKD2 and matrix ELAC2.
# At scarce TFAM compare RNA19 against Glu-ND6 as either site varies.
start: dict[Stock, Quantity] = {
    site: 1 * U,
    **{s: 0 * U for s in (occupied, docked, closed, complexed, two, five, elongating, assisted, short)},
}
