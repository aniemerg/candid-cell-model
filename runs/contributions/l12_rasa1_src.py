"""P20936, PMID 11389730. Human p120GAP phosphorylation by c-Src
inhibited stimulation of Ha-Ras GTPase in vitro. Restrict transfer
to a membrane pulse where HRAS and free RASA1 encounter the available
adhesion Src cohort. Lck is not interchangeable in that study.

Compare HRAS-GTP residence with and without mark transfer at fixed
Src. Turn off alternative NRAS and docking inputs for this comparison.
Include both encounter complexes in HRAS-GTP and RASA1 totals. The two
phosphorylated states store one extra phosphate until protein loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_fscn1 import FascinMark, atp_c, adp_c
from runs.contributions.l06_hras import HrasEncounter, on, off, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_met_pxn import enzyme
from runs.contributions.l12_rasa1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class GapMark(FascinMark):
    source = (
        "Assume one effective ATP transfer at 1/(U² T) as in BCAR3. "
        "Site unresolved. No reset on this short interval."
    )


class AttenuatedGap(HrasEncounter):
    source = (
        "Assume unchanged binding and escape, with half the 1/T "
        "l06_hras catalytic rate. The direction is experimental. "
        "The split between binding and catalysis is hypothetical."
    )


marked = cell.stock(cytosol, "src_marked_rasa1", U)
held = cell.stock(cytosol, "src_marked_rasa1_hras_gtp", U)
parts: tuple[Component, ...] = (
    GapMark(kinase=enzyme, free=active, marked=marked, atp=atp_c, adp=adp_c),
    AttenuatedGap(gap=marked, on=on, off=off, complex_=held, pi=phosphate_c, hydrolysis=0.5 / T),
    Access(pool=marked).named("src_marked_rasa1_access"),
    Access(pool=held).named("marked_rasa1_hras_access"),
    degradation(marked, 0.05 / T, source="Match free RASA1 turnover, including the mark."),
)
start: dict[Stock, Quantity] = {marked: 0 * U, held: 0 * U}
