"""HIPK2 phosphorylates MeCP2 on Ser80, which lengthens its stay on methylated DNA.

Reactome R-HSA-9022314 (release 99, nucleoplasm): HIPK2
phosphorylates MECP2. Bracaglia et al. 2009 (EMBO Rep 10:1327, PMID
19820693): HIPK2 binds MeCP2 and phosphorylates Ser80 in vitro and
in vivo, and the two cooperate in apoptosis. Tao et al. 2009 (PNAS
106:4882, PMID 19225110), rodent brain and S80A knock-in mice: S80A
lowers MeCP2 chromatin association at several promoters in resting
neurons, and calcium influx dephosphorylates Ser80. Abstracts only.
No rate, occupancy or stoichiometry of the mark is taken.

Already present. Free nuclear MeCP2 binds the methylated BDNF
promoter and other maintained CpG with a 2 T residence (l07_mecp2).
HIPK2 is an optional nuclear pool that is SUMOylated on K25 and then
holds HDAC3 (l07_hipk2_sumo). It had no kinase reaction.

Model. Unmodified HIPK2 transfers one phosphate from ATP to free
MeCP2. The Ser80 form binds the same two site pools with the same
capture and twice the residence. It is reset to plain MeCP2 by one
first-order step that releases the phosphate.

What distinguishes the changed form. The longer stay keeps more
MeCP2 on methylated sites at equal total reader, so BDNF template
is withheld longer and maintained CpG is shielded from TET2 for
longer. HIPK2 that is SUMOylated leaves the kinase pool, so SUMO
transfer lowers the mark, and the mark falls with ATP. Sum plain,
Ser80, Thr308, site-bound and corepressor-held forms for MeCP2.

Assumed. Only free MeCP2 is the substrate. The twofold residence
is illustrative. Ser80 sites recruit no corepressor here, a
simplification. The reset absorbs an unidentified phosphatase, and
its acceleration by calcium is not represented. The apoptotic role
is not represented. The hepatocyte half-life in the packet (120
and 136 h, PMID 29449567) has no hours-to-T mapping and is not
used. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l07_mecp2 as m
from runs.contributions.l04_mecp2_t308 import MarkReset
from runs.contributions.l07_dnmt1 import full
from runs.contributions.l07_hipk2_sumo import hipk2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class SerineTransfer(Component):
    source = (
        "R-HSA-9022314, PMID 19820693. HIPK2, free MeCP2 and ATP drive "
        "the transfer. Borrow the 0.25/(U² T) kinase substrate scale used "
        "for Thr308 in l04_mecp2_t308. HIPK2 is retained."
    )
    kinase: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(
        rate=activity * kinase * reader * atp,
        per_cycle=[move(1, reader, marked), move(1, atp, adp)], publish_extent=True,
    )


class MarkedSiteCapture(m.MethylSiteCapture):
    source = (
        "PMID 19225110, direction only: Ser80 phosphate supports "
        "chromatin association. Keep the l07_mecp2 1/(U T) capture and "
        "assume 4 T residence, twice the plain form."
    )


class SerineReset(MarkReset):
    source = (
        "Assumed first-order removal at 0.25/T, a 4 T mark lifetime, "
        "absorbing an unidentified phosphatase. One phosphate per reset."
    )


marked, at_bdnf, at_cpg = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_mecp2_ps80", "bdnf_mecp2_ps80", "other_cpg_mecp2_ps80",
))
parts: tuple[Component, ...] = (
    SerineTransfer(kinase=hipk2, reader=m.mecp2, marked=marked, atp=atp_c,
                   adp=adp_c).named("l04_mecp2_s80_transfer"),
    *(MarkedSiteCapture(factor=marked, site=site, occupied=held,
                        release=0.25 / T).named(f"l04_mecp2_s80_{label}_capture")
      for label, site, held in (("bdnf", m.promoter, at_bdnf), ("cpg", full, at_cpg))),
    SerineReset(marked=marked, plain=m.mecp2, phosphate=phosphate_c).named("l04_mecp2_s80_reset"),
    # Two captures and the reset draw the free Ser80 form. Free MeCP2,
    # the BDNF promoter and maintained CpG keep their policies in
    # l07_mecp2, l07_carf and l02_tet2. Only release draws the bound forms.
    RemodelerAccess(pool=marked).named("l04_mecp2_s80_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
