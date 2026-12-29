"""EGFR-positive early endosomes recruit PI3KC2alpha to make PI(3,4)P2.

With a mobile kinase pulse compare early PI4P left for Sac2 and
PI3K-C2gamma and the PI3P that INPP4A makes from early PI(3,4)P2,
with and without internalized EGFR. The same mobile kinase supplies
the pit and TGN cohorts. Count it once across mobile, pit, Golgi and
early endosomal stocks. Each PI(3,4)P2 costs one PI4P and one ATP.
Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_inpp4a import substrate as early_pi34p2
from runs.contributions.l11_inpp5f import internal as early_pi4p
from runs.contributions.l11_pik3c2a import mobile
from runs.contributions.l11_pik3c2b import EndosomePiThreeKinase
from runs.contributions.l12_trak1 import early as endosomal_egfr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomeKinasePartition(Component):
    source = (
        "R-HSA-1676206 O00443, monomeric catalyst. PMID 10805725 "
        "(measured, A431 and other lines): EGF rapidly recruits "
        "PI3K-C2alpha to a phosphotyrosine complex containing the EGF "
        "receptor, and the enzyme prefers PtdIns and PtdIns4P in "
        "vitro. PMID 21081650 (measured, shRNA): PI3KC2alpha "
        "relocalizes to cargo-positive vesicles and is needed to "
        "recruit EEA1. Keep recruitment conditional on the l12_trak1 "
        "internalized EGFR that retains phosphotyrosine, read without "
        "consuming it because the complex stoichiometry is unresolved. "
        "Dynamin-independent cargo is not modeled. Assume unit receptor "
        "half response, 1/T capture and the 2 T residence of the same "
        "kinase at pits. Bound kinase is protected and returns to the "
        "mobile pool, whose supply, loss and sharing stay in "
        "l11_pik3c2a with the hepatocyte copies and half-life "
        "(PMID 35579278 row 2027, PMID 29449567 row 3426). No "
        "copies/U or hours/T mapping."
    )
    soluble: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=arrival * soluble * receptor / (1 * U + receptor),
                 per_cycle=[move(1, soluble, recruited)], publish_extent=True)
    leave = cycle(rate=release * recruited, per_cycle=[move(1, recruited, soluble)])


class EarlyPiFourThreeKinase(EndosomePiThreeKinase):
    source = (
        "O00443 RHEA:18373 PI4P + ATP = PI(3,4)P2 + ADP on the "
        "l11_inpp5f early PI4P, forming the l11_inpp4a early PI(3,4)P2 "
        "that INPP4A turns into PI3P. PI3K-C2gamma and Sac2 use the "
        "same PI4P. Borrow the beta isoform 0.12 U ATP midpoint and "
        "1/T turnover at unit accessible PI4P, as the pit and TGN "
        "cohorts of this kinase do. Its PI branch at this membrane "
        "is left to R-HSA-1675939. Mg and protons buffered. The "
        "catalyst is retained."
    )


recruited = cell.stock(cytosol, "early_endosomal_pik3c2a", U)
parts: tuple[Component, ...] = (
    EndosomeKinasePartition(soluble=mobile, recruited=recruited,
                            receptor=endosomal_egfr).named("l11_early_pik3c2a_partition"),
    EarlyPiFourThreeKinase(enzyme=recruited, substrate=early_pi4p, product=early_pi34p2,
                           atp=atp_c, adp=adp_c).named("l11_early_pik3c2a_pi34p2"),
)
start: dict[Stock, Quantity] = {recruited: 0 * U}
