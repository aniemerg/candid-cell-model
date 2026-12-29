"""An MITF-M dimer on the SIRT1 promoter feeds the inducible SIRT1 message.

R-HSA-9854920. Reactome cites chromatin immunoprecipitation of
MITF-M on the SIRT1 promoter (PMID 21258399, melanoma cells) and
MITF-M knockdown lowering SIRT1 message and protein and the
deacetylation of SIRT1 targets such as TP53, with less
proliferation and more senescence (PMID 24742694, melanoma lines
and biopsies). Only the Reactome summation was read. It gives no
site position, fold change or rate.

Use the MITF-M dimer of l05_mitf, present only in a melanocyte
lineage comparison. One dimer holds one SIRT1 promoter unit,
separate from the CLOCK-responsive unit of l07_clockac. Its output
joins the one inducible SIRT1 message of l07_sirt1_expression, so
decay and the twofold ceiling on effective SIRT1 supply stay with
their owner and the CLOCK and MITF-M inputs share that ceiling.
Contact rates and the 0.001 U template weight are borrowed.
Acetylated or SUMO-marked MITF-M is not given a different weight.

Compare an MITF-M pulse with none at matched CLOCK input. Follow
inducible message, free SIRT1, its NAD use and the deacetylation
routes that draw it. The dimer held here is lost to the PMEL,
CDH1, EDIL3, ITGA2 and SERPINE1 sites. One dimer per occupied
unit, returned intact. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l05_mitf as mitf, l07_sirt1_expression as sirt, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.nuclear_inventory import cell, nucleus


class MitfSirtSite(PromoterBinding):
    source = "PMID 21258399 for occupancy. Borrow open-dependent 1/(U T) binding and 2 T residence."


class MitfSirtOutput(MNTTemplate):
    source = "PMID 24742694 for direction. Borrow the MNT productive weight and rapid export per occupied unit."


site, occupied = (cell.stock(nucleus, key, U) for key in ("sirt1_mitf_site", "sirt1_mitf_m_dimer"))
# The dimer keeps its one policy in l05_mitf. The message is drawn only by
# its decay with its owner. Both site states are drawn by one component.
parts: tuple[Component, ...] = (
    MitfSirtSite(free=mitf.free, vacant=site, bound=occupied, opened=ac.opened,
                 closed=ac.closed).named("l07_sirt1_mitf_site"),
    MitfSirtOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=occupied, message=sirt.message).named("l07_sirt1_mitf_output"),
)
# Borrow the 0.001 U template weight of other single promoters.
start: dict[Stock, Quantity] = {site: 0.001 * U, occupied: 0 * U}
