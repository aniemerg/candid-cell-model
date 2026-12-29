"""Intestinal epithelial SOX4 synthesis depends on ZNF800 occupancy.

Q2TB10, PMID 37883554. Human small intestine organoid evidence
supports negative regulation of SOX4. Represent one effective site,
silent during occupancy, with other activators permissive. Follow
the nuclear SOX4 chains first. The downstream EZH2 response from
PMID 23764001 is a separate epithelial transfer assumption, conditional
on availability of that locus. No cell fate transition is inferred.

Compare 0.001 U responsive SOX4 sites with and without ZNF800, at
equal initial SOX4. Follow translation demand, EZH2 occupancy and
new PRC2 assembly. Sum free plus occupied for the site pulse and
include occupied in ZNF800. Count SOX4 once in each occupied EZH2
site. Use rapid message export and nuclear protein arrival.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_sox4 import sox4
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SoxFourOutput(MNTTemplate):
    source = "PMID 37883554. Borrow MNT basal completion allocation per free site."


factor, site, silent = (cell.stock(nucleus, k, U) for k in ("available_znf800", "sox4_site", "sox4_znf800"))
message, inactive, busy = (cell.stock(cytosol, "sox4_" + k, U) for k in ("mrna", "inactive", "ribosomes"))
start: dict[Stock, Quantity] = {x: 0 * U for x in (factor, site, silent, message, inactive, busy)}
parts: tuple[Component, ...] = (
    pt.synthesis(factor, 0 * U / T, source="Optional intestinal ZNF800 supply."),
    PromoterBinding(free=factor, vacant=site, bound=silent, opened=ac.opened, closed=ac.closed).named("sox4_znf800_binding"),
    SoxFourOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=site, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("sox4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=sox4).named("translate_sox4"),
    *(pt.degradation(x, 0.1 / T, source="Assume free 10 T lifetime, protected when bound.") for x in (factor, sox4)),
    *(RemodelerAccess(pool=x).named(f"znf800_access_{i}") for i, x in enumerate((factor, sox4))),
)
