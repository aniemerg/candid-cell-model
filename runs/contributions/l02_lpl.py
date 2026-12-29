"""P06858, PMID 27929370. N-terminal ANGPTL4 catalyzes loss of
LPL activity by unfolding. Select an extracellular unprotected
cohort with permissive APOC2, excluding GPIHBP1-bound material.
l05_cangptl4 supplies the fragment during surface cleavage. Compare
FATP4 trapping across precursor pulses at matched triolein input.
l07_lpl_pparg supplies the accessible enzyme itself.

PMID 2663075 purified human postheparin LPL with APOC2. Apparent
triolein Km 1.0 mM. Assume 1 mM accessible emulsion per U locally.
Lump two ester hydrolyses into monoolein plus two free oleates.
One glycerol backbone retained per particle lipid, water buffered.
Count free and inactive LPL separately until retirement. Cytosol
indexes the extracellular boundary as in l08_fatp4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_cangptl4 import nterm
from runs.contributions.l08_fatp4 import outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class LipoproteinLipolysis(Component):
    source = (
        "Assume 1 U/T cleavage at 1 U LPL and 1 U lipid. Assume "
        "spontaneous 20 T lifetime shortened by an additional 0.5/T "
        "hazard at unit inhibitor. No calibration to plasma abundance."
    )
    enzyme: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    fatty: Stock = reads_amount(U)
    basal = parameter(0.05 / T, nonnegative=True)
    induced = parameter(0.5 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    unfold = flow(source=enzyme, target=inactive, rate=(basal + induced * inhibitor) * enzyme,
                  publish_total=True)
    cut = cycle(rate=turnover * enzyme * lipid / (half + lipid),
                per_cycle=[move(1, lipid, remaining), form(2, fatty)], publish_extent=True)


active, inactive, triolein, monoolein = states = tuple(cell.stock(cytosol, label, U) for label in (
    "outside_accessible_lpl", "outside_unfolded_lpl", "outside_triolein", "outside_monoolein",
))
parts: tuple[Component, ...] = (
    LipoproteinLipolysis(enzyme=active, inhibitor=nterm, inactive=inactive, lipid=triolein,
                         remaining=monoolein, fatty=outside),
    Access(pool=active).named("lpl_unfolding_access"),
    # Mature LPL now arrives from the translation and delivery of the
    # PPARgamma-driven LPL message in l07_lpl_pparg, which owns that
    # source. The zero-rate placeholder that stood here was removed.
    degradation(active, 0.05 / T, source="Assume 20 T free clearance independently of unfolding."),
    degradation(inactive, 0.05 / T, source="Assume matched clearance of unfolded protein."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
