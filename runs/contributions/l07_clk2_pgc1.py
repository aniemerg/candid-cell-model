"""Attenuate hepatic PCK1 coactivation through CLK2 phosphorylation.

OPM-P01308-Q9UBK2 identifies insulin as upstream context. PMID 20074525
reports insulin/Akt-dependent CLK2 and direct SR-domain phosphorylation
of PGC-1alpha in mouse liver work. Use the existing active nuclear CLK2
pulse as the downstream input. No direct insulin catalysis. Resolve
one effective SR phosphate, leaving specific positions and additional
transfers open. Assume rapid ATP exchange and no reset during the pulse.

Select a hepatic PGC-1alpha subset with permissive HNF4A and glucocorticoid
receptor context (PMID 11557972), separate from the AMPK muscle cohort.
Compare active CLK2 at fixed hepatic input and PCK1 synthesis setting.
Only unmodified SR supports the PCK1 increment. Measure PEP and GTP
turnover. Total coactivator is conserved across the two forms.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_clk2 import active, atp_c, adp_c
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l07_pck1 import competent
from runs.nuclear_inventory import cell, nucleus


class SrPhosphorylation(MitfKinase):
    source = "PMID 20074525. Borrow CLK2 B56 beta transfer coefficient 1/(U² T)."


marked = cell.stock(nucleus, "hepatic_sr_phospho_ppargc1a", U)
parts: tuple[Component, ...] = (
    SrPhosphorylation(enzyme=active, before=competent, after=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
