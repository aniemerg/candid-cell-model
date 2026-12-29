"""A DLX5 translation delay separates BMP signaling from RUNX2-II.

P56178 PMID 12815054 reports immediate Dlx5 induction by BMP2/4
and a translation requirement for Runx2 induction. Use SMAD1-SMAD4
with CBP as an effective input in an osteogenic BMP2/4 context,
without assigning direct SMAD binding or generalizing to all ligands.
PMID 16115867 supports three Dlx5 elements in the distal Runx2 P1
promoter. Collapse them to one effective footprint for the responsive
fraction. Transfer direction from osteogenic models to human as a
hypothesis. No P2 contribution.

Compare a 0.001 U promoter cohort each at matched BMP2 and varied
SOSTDC1. Follow SMAD6 competition, DLX5, cytosolic RUNX2 capture by
SMURF1 and WWP1 and shared proteasome use. Count two phospho-SMAD1,
one SMAD4 and CBP per DLX5 site and one DLX5 per occupied P1.
Track only the pre-import, turnover-eligible share of RUNX2-II.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad import bound
from runs.contributions.l09_wwp1 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class BoneSite(PromoterBinding):
    source = "Match SMAD6 1/(U T) open-site capture and 2 T residence at both steps."


class BoneTemplate(MNTTemplate):
    source = "Assume MNT completion weights with rapid export and rapid nuclear entry of DLX5."


dlx = cell.stock(nucleus, "free_dlx5", U)
start: dict[Stock, Quantity] = {dlx: 0 * U}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=dlx).named("dlx5_access"),
    degradation(dlx, 0.1 / T, source="Assume 10 T free factor lifetime as for HNF4A."),
)
for gene, regulator, protein in (("dlx5", bound, dlx), ("runx2_p1", dlx, client)):
    site, occupied = (cell.stock(nucleus, gene + suffix, U) for suffix in ("_site", "_induced"))
    message, inactive, busy = (cell.stock(cytosol, gene + suffix, U)
                               for suffix in ("_mrna", "_inactive", "_ribosomes"))
    start.update({s: 0 * U for s in (site, occupied, message, inactive, busy)})
    parts += (
        BoneSite(free=regulator, vacant=site, bound=occupied, opened=ac.opened,
                 closed=ac.closed).named(gene + "_contact"),
        BoneTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=occupied, message=message).named(gene + "_template"),
        tr.MessageDecay(message=message, inactive=inactive).named(gene + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=busy, product=protein).named("translate_" + gene),
    )
