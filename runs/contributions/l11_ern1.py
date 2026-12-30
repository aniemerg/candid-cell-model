"""Phosphorylation of assembled ERN1 permits XBP1 processing.

Supply a short pulse of ER-associated unspliced message and paired
sensor. Track unspliced + paired exons + spliced template, one intron
per cleavage and ribosome demand during XBP1s production. Omit XBP1u
translation in this prelocalized cohort. No transcriptional feedback.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SensorSplicing(Component):
    source = (
        "O75460 RHEA:17989. PMID 35500653 mouse cells link Ser724 "
        "autophosphorylation with RNase activity. Assume one sentinel "
        "site per subunit, rapid paired phosphorylation in preassembled "
        "dimers and 2 T reset with buffered phosphatase. PMID 25087875 "
        "RTCB joins XBP1 exons. Use a distinct cytosolic ligase cohort "
        "on the ER face and borrow nuclear RTCB unit turnover and "
        "GTP accounting. Assume 1/T phosphorylation and paired cleavage "
        "at unit inputs. Buffer metals and water."
    )
    dimer: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    exons: Stock = reads_amount(U)
    intron: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    kinase = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    nuclease = parameter(1 / (U * T), nonnegative=True)
    ligation = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=kinase * dimer * atp,
                     per_cycle=[move(1, dimer, marked), move(2, atp, adp)])
    reset = cycle(rate=removal * marked, per_cycle=[move(1, marked, dimer), form(2, pi)])
    cut = cycle(rate=nuclease * marked * precursor,
                per_cycle=[move(1, precursor, exons), form(1, intron)], publish_extent=True)
    join = cycle(rate=ligation * ligase * exons * donor,
                 per_cycle=[move(1, exons, message), move(1, donor, spent), form(1, ppi)], publish_extent=True)


dimer, marked, ligase, precursor, exons, intron, message, busy, product = (
    cell.stock(cytosol, name, U) for name in
    ("er_ern1_dimer", "er_ern1_dimer_ps724", "er_facing_rtcb", "er_xbp1u_mrna", "xbp1_exon_pairs",
     "xbp1_excised_intron", "xbp1s_mrna", "xbp1s_ribosomes", "xbp1s_protein")
)
parts: tuple[Component, ...] = (
    SensorSplicing(dimer=dimer, marked=marked, ligase=ligase, precursor=precursor, exons=exons, intron=intron,
                   message=message, atp=atp_c, adp=adp_c, pi=phosphate_c, donor=gtp, spent=gmp, ppi=ppi),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=product).named("translate_xbp1s"),
    *(part for protein in (dimer, ligase) for part in (
        synthesis(protein, 0 * U / T, source="Optional preassembled ER processing cohort."),
        degradation(protein, 0.1 / T, source="Borrow RTCB 10 T mean lifetime. Marked dimers protected."),
    )),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (dimer, marked, ligase, precursor, exons, intron, message, busy, product)
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=product).named("bl_l11_ern1_product_access"),
)
