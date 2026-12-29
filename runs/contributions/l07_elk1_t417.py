"""Partition PRP4K between RNA processing and ELK1 activation.

OPM-Q13523-P19419. PMID 10799319 reports T417 phosphorylation by
activated human PRP4K and ELK1 activation in COS-7 cells. Select
the responsive fraction of free PRP4K. Assume matched activity at
FOS with S383P after docking. Keep T417 separate from calcineurin's
S383 substrate. Track alternate first marks and omit double marking
during this pulse.

At equal available ELK1 and ATP, vary SRSF1 input and compare FOS
RNA and PRP4K available for tri-snRNP recruitment. Count one ELK1
and kinase in the encounter, one phosphate in each T417P promoter
or free form. Free retirement removes the attached phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_elk1 as elk, l07_srf_s103 as sre, transcription as tx
from runs.contributions.l04_prp4_srsf1 import Prp4Priming, tri
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ElkPriming(Prp4Priming):
    source = "Assume shared SRSF1 scales, 0.5 T encounter and 0.5 T transfer at unit stocks."


held, marked, resident = (
    cell.stock(nucleus, key, U) for key in ("prp4k_elk1", "elk1_pt417", "fos_srf_elk1_pt417")
)
parts: tuple[Component, ...] = (
    ElkPriming(kinase=tri.kinase, substrate=elk.plain, held=held, primed=marked,
               atp=tri.atp_c, adp=tri.adp_c),
    elk.RemodelerAccess(pool=marked).named("elk1_t417_access"),
    degradation(marked, 0.1 / T, source="Match S383P mean free lifetime of 10 T."),
    elk.PromoterBinding(free=marked, vacant=elk.f.vacant, bound=resident, opened=ac.opened,
                        closed=ac.closed).named("fos_t417_capture"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, marked, resident)}
sites = {"resident": resident}
for label, site in sre.loaded.items():
    occupied = cell.stock(nucleus, f"fos_sre_srf_{label}_elk1_pt417", U)
    sites[label] = occupied
    start[occupied] = 0 * U
    parts += (sre.ElkDock(scaffold=site, partner=marked, assembled=occupied).named(f"sre_t417_{label}"),)
parts += tuple(
    sre.SreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=site, message=elk.f.rna).named(f"fos_t417_{label}")
    for label, site in sites.items()
)
