"""Signal peptidase turns Sec61-bound preproghrelin into the MBOAT4 substrate.

With a targeted preproghrelin pulse vary assembled SPC or free Sec61 sites
and compare ER proghrelin, octanoyl transfer, COPII export and PC1/3
products. Chains waiting at the channel are not acylated or exported.
Count one signal peptide per proghrelin made and one Sec61 site per
occupied chain, returned on cleavage. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_mboat4 import plain
from runs.contributions.l05_preprogip import GipSignalRemoval
from runs.contributions.l06_cdh1_spc import active
from runs.contributions.l06_srpsec61 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class GhrelinSignalRemoval(GipSignalRemoval):
    source = (
        "R-HSA-422051 Q9UBU3, event references PMID 18396350 and "
        "PMID 19280057. UniProt signal 1-23 leaves 94-residue "
        "proghrelin with ghrelin Gly1 at its N terminus. PMC2504781 "
        "GOAT recognition lies in the first five ghrelin residues, so "
        "treat only cleaved chains as acylation and export substrate, "
        "assumed complete. Catalyst is the assembled SPC pool with "
        "SEC11A or SEC11C plus SPCS1/2/3 from l06_cdh1_spc and "
        "l11_spcs2, read and retained, no paralog preference. Borrow "
        "the preproGIP Sec61 handoff 1/(U T), SPC 1/T turnover and 1 U "
        "midpoint. PMID 35579278 EV2 Table 3 rows 4952 and 8764 estimate "
        "1.23e6 SEC11A and 1.39e6 SEC11C copies per hepatocyte, "
        "PMID 29449567 Data 2 rows 4256 and 4560 half-lives near 200 "
        "and 163 h. Not mapped to U or T, SPC supply and loss keep "
        "their one owner. Water buffered, signal peptide fate omitted."
    )


cargo, occupied, signal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "targeted_preproghrelin", "sec61_preproghrelin", "er_ghrelin_signal_peptide",
))
parts: tuple[Component, ...] = (
    GhrelinSignalRemoval(cargo=cargo, channel=site, occupied=occupied, enzyme=active,
                         processed=plain[0], signal=signal).named("l11b_preproghrelin_signal_removal"),
    synthesis(cargo, 0 * U / T, source=(
        "Optional gastric endocrine preproghrelin supply. GHRL message and "
        "translation are not modeled, zero in other cell states."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
