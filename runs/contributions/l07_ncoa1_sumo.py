"""NCOA1 modification partitions a common coactivator across ER and PR.

R-HSA-4085296, PMID 12529333. Track the first SUMO1 at either major
site K732 or K774, with further modification outside the pulse.
Represent enhanced PR association by a twofold capture coefficient.
Do not assign direct stabilization to SUMO1. Free forms have matched
loss and both retain ER contact. Hold the tag until free turnover.
Count the modified client once across free and each receptor state.

At matched PR-B sites and ESR1 compare zero and 0.5 U NCOA1 with
limiting charged UBC9. PR-bound NCOA1 protects the receptor from
PIAS3 until release. Preserve the original per-site PR reporter
weight on both contacts. Only the branch of PR sites removed from
l10_pgr.occupied contributes here. Follow reporter RNA and K14ac.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_ncoa1 as n, l10_pgr as pr, transcription as tx
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_znf131 import EnhancedCapture
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import cell, nucleus


class Src1Tag(DNMT1Conjugation):
    source = "PMID 12529333. Borrow effective 1/(U T) UBC9 transfer to one accessible site."


class PrEnhanced(EnhancedCapture):
    source = "PMID 12529333. Assume 2/(U T) association and 2 T dwell for modified coactivator."


tagged, er, plain_pr, tagged_pr = (
    cell.stock(nucleus, key, U) for key in (
        "sumo1_ncoa1", "esr1_sumo1_ncoa1", "prb_site_ncoa1", "prb_site_sumo1_ncoa1",
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, er, plain_pr, tagged_pr)}
parts: tuple[Component, ...] = (
    Src1Tag(loaded=charged, spent=free, reader=n.free, modified=tagged),
    n.SRC1Recruitment(scaffold=n.esr1, partner=tagged, assembled=er).named("tagged_src1_er"),
    n.SRC1Transfer(enzyme=er, acceptor=n.h3, marked=n.h3ac, donor=n.acetyl_coa,
                   coa=n.coa).named("tagged_src1_k14"),
    n.SRC1Recruitment(scaffold=pr.occupied, partner=n.free, assembled=plain_pr).named("src1_prb"),
    PrEnhanced(receptor=pr.occupied, partner=tagged, held=tagged_pr),
    *(pr.PrbOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=site, message=pr.rna).named(f"src1_pr_output_{i}")
      for i, site in enumerate((plain_pr, tagged_pr))),
    RemodelerAccess(pool=tagged).named("sumo1_ncoa1_access"),
    pt.degradation(tagged, 0.05 / T, source="Match free NCOA1 20 T lifetime. Lost tag exits with protein."),
)
