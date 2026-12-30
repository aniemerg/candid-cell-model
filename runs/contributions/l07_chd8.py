"""CHD8 recruitment limits NKD2 output and TGF-alpha escort supply.

R-HSA-9944646, PMID 18378692. CHD8 interacts with beta-catenin and
occupies responsive promoters including NKD2. Model a permissive
epithelial context with buffered TCF/LEF. Only nuclear CTNNB1-bound
templates transcribe here. Assume subsequent CHD8 binding suspends
that share until release. This black-box repression does not establish
ATP stoichiometry or require the chromatin remodeling activity.

Allocate 0.001 U of background Pol II weight to vacant and compare
0 versus 1 U CHD8. Sum vacant, responding and silent for promoter
balance. Include both occupied states in nuclear CTNNB1. Follow
translated NKD2 into cargo delivery and competing RNF25 tagging.
Count free, escorting, tagged, proteasome-bound and degraded NKD2
against the input plus translation. No independent protein loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_kdm2a import client as beta
from runs.contributions.l09_rnf25 import client as nkd2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class BetaTemplate(PromoterBinding):
    source = "PMID 18378692. One CTNNB1 per exposed site, 1/(U T) capture and 2 T residence."


class Chd8Contact(NucleosomeContact):
    source = "PMID 18378692. Assume one full-length CHD8 per occupied template on reader timescales."


class Nkd2Output(MNTTemplate):
    source = (
        "R-HSA-9944646. Borrow MNT template weight. Processing and export "
        "implicit. Assume rapid maturation to the available escort after translation."
    )


chd8 = cell.stock(nucleus, "available_full_length_chd8", U)
vacant, responding, silent = (
    cell.stock(nucleus, f"nkd2_{state}", U) for state in ("vacant", "ctnnb1", "ctnnb1_chd8")
)
message, inactive, engaged = (
    cell.stock(cytosol, f"nkd2_{state}", U) for state in ("mrna", "inactive_mrna", "ribosomes")
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (chd8, vacant, responding, silent, message, inactive, engaged)
}
parts: tuple[Component, ...] = (
    BetaTemplate(free=beta, vacant=vacant, bound=responding, opened=ac.opened, closed=ac.closed),
    Chd8Contact(reader=chd8, free=responding, bound=silent),
    RemodelerAccess(pool=responding).named("nkd2_response_access"),
    RemodelerAccess(pool=chd8).named("chd8_access"),
    Nkd2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=responding, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("nkd2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=nkd2).named("translate_nkd2"),
    pt.synthesis(chd8, 0 * U / T, source="Conditional CHD8 pulse."),
    pt.degradation(chd8, 0.1 / T, source="Assume 10 T free lifetime and protection when bound."),
)


from runs.protein_lifetimes import lifetime as measured_lifetime

life_chd8 = measured_lifetime("CHD8", chd8)
parts = life_chd8.renew(parts)
start.update(life_chd8.start)
