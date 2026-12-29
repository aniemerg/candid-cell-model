"""Docked NCK2 relays soluble SOS1 to the membrane exchange pool.

UPB-O43639-Q07889 (UniProtKB 2026_04, Q07889 SUBUNIT). PMID 10026169
(Braverman and Quilliam 1999, J Biol Chem 274:5542; NIH 3T3 cells).
Grb4, now NCK2, has three SH3 domains and one SH2 domain. Like Nck it
associated with receptor tyrosine kinases and with the SH3-binding
proteins PAK, Sos1 and PRK2, and it synergized with v-Abl and Sos to
induce gene expression through Elk-1. The abstract does not say which
domain holds Sos1 or measure Ras loading.

Measured: the SOS1 contact and the direction of the Elk-1 response.
Assumed: the Grb2-like reading, in which NCK2 docked by its SH2 on a
phosphotyrosine motif brings SOS1 to the membrane. Follow the relay
form of l06_irs_grb2. The docked NCK2 of l12_nck2 captures one
soluble SOS1 and then hands it to the shared membrane SOS1 of
l11_nras, where NRAS, HRAS and KRAS renewal, allosteric HRAS capture
and EPS8L1 already use it.

Docking context: this cell docks NCK2 on phosphorylated nephrin, not
on a receptor kinase. The same SH2 function is used and the context
is the podocyte pulse of l10_nephrin, so the route is silent without
marked nephrin, NCK2 and soluble SOS1. NCK2 that carries SOS1 is not
counted as a branch signal for Arp2/3 until handoff. That exclusivity
is assumed. The SH3 domains could serve both. The oncogenic kinase
used in the source assay is not modeled.

SOS1 is listed in a GTPase complex and NCK2 as cytoplasmic. The relay
joins them at the membrane. NCK2 hepatocyte copies (1.2e4, PMID
35579278 EV2 Table 3 row 2344) are whole-cell and set no U here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_nras import gef
from runs.contributions.l12_nck2 import held
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdaptorRelay(Component):
    source = (
        "PMID 10026169, qualitative. Assumed: one SOS1 per docked NCK2, "
        "1/(U T) capture and a 1 T handoff, the reset scale of the "
        "GRB2 relay in l06_irs_grb2. Handoff is one way: delivered "
        "SOS1 then follows the 10 T membrane residence owned by "
        "l11_nras. Soluble SOS1 here is free of GRB2 and is a separate "
        "supplied pool from the recruitable GRB2:SOS1 of l07_egfr_mek2."
    )
    docked: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * docked * soluble,
                    per_cycle=[move(1, docked, loaded), spend(1, soluble)])
    release = cycle(rate=handoff * loaded,
                    per_cycle=[move(1, loaded, docked), form(1, delivered)], publish_extent=True)


soluble = cell.stock(cytosol, "nck_recruitable_sos1", U)
loaded = cell.stock(cytosol, "nphs1_pY_nck2_sos1", U)
# Docked NCK2 keeps its policy in l12_nck2. Membrane SOS1 is only formed
# here. The two new pools are drawn by this component alone.
parts: tuple[Component, ...] = (
    AdaptorRelay(docked=held, soluble=soluble, loaded=loaded,
                 delivered=gef).named("l12b_nck2_sos1_relay"),
)
# Compare Ras-GTP and Arp2/3 recruitment at equal marked nephrin and NCK2
# as soluble SOS1 varies. Count SOS1 across soluble, loaded and membrane
# states until its existing retirement. Loaded holds one NCK2, one marked
# motif and its phosphate. A closed SOS1 pulse, absent by default.
start: dict[Stock, Quantity] = {soluble: 0 * U, loaded: 0 * U}
