"""UPM-P11310 ACADM acetylation and its removal by SIRT3.

UniProt P11310 PTM: acetylation near the cofactor site could lower
activity and could be removed by SIRT3 Q9NTG7. PMID 24121500,
recombinant enzymes: acetylation of LCAD at two lysines flanking
conserved FAD-coordinating residues impeded substrate binding and
lowered catalytic efficiency, and SIRT3 restored activity. MCAD has
lysines at the equivalent positions and was efficiently
deacetylated by SIRT3 after chemical acetylation. The activity
loss was measured for LCAD, so for MCAD it is borrowed.

Here matrix acetyl-CoA acetylates active MCAD without an enzyme,
as PMID 23946487 shows for matrix proteins at matrix pH and
acetyl-CoA levels, and SIRT3 removes the mark with NAD+. The
acetylated tetramer is taken as inactive, an upper contrast and
not a measured MCAD effect. One mark per tetramer unit is counted.
Chains and the two lysines are not resolved.

Connections. Acetyl-CoA is the end product of the oxidation MCAD
feeds, so its buildup now holds back octanoyl-CoA oxidation and
ETF reduction, and with them the C6 and C4 steps of l03_acads.
Relief needs SIRT3 and matrix NAD+, which SOD2, PDHA1, IDH2 and
ACSS1 deacetylation also use, so a low NAD+ to NADH ratio leaves
more MCAD marked. The acetyl group leaves as acetyl-ADP-ribose.
CoA returns at marking.

Matrix acetyl-CoA starts empty, so nothing is marked until the
cell makes it. MCAD has no default loss in l07_acadm and the
marked form has none either. Mathieson PMID 29449567 Data 2 row 45,
227.889 and 268.583 h, is not applied. Protein is conserved
between the two forms. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l03_sirt3 import sirt, nad, nam, acetyl_adpr
from runs.contributions.l03_sirt3_sod2 import SiteDeacetylation
from runs.contributions.l10_etf import mcad
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixAcetylation(Component):
    source = (
        "Assumed. Second order in active MCAD and matrix acetyl-CoA at "
        "0.02/(U T), twentyfold below the SIRT3 turnover of 0.4/T, so "
        "that with unit SIRT3 and NAD+ only a few percent rests marked "
        "at unit acetyl-CoA. PMID 23946487 gives the chemistry and no "
        "rate for this protein."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    marking = parameter(0.02 / (U * T), nonnegative=True)
    mark = cycle(rate=marking * enzyme * donor,
                 per_cycle=[move(1, enzyme, modified), move(1, donor, free)], publish_extent=True)


modified = cell.stock(matrix, "acetylated_mcad", U)
parts: tuple[Component, ...] = (
    MatrixAcetylation(enzyme=mcad, donor=acetyl_coa, free=coa,
                      modified=modified).named("l03b_mcad_acetylation"),
    SiteDeacetylation(enzyme=sirt, modified=modified, product=mcad, donor=nad,
                      nicotinamide=nam, released=acetyl_adpr).named("l03b_sirt3_mcad"),
)
# Active MCAD keeps its policy in l10_etf and matrix acetyl-CoA its
# policy in l01_nags. Illustrative: at fixed octanoyl-CoA compare ETF
# reduction with SIRT3 at one and zero U as acetyl-CoA accumulates.
start: dict[Stock, Quantity] = {modified: 0 * U}
