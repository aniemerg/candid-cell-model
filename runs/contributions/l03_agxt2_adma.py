"""GP-Q9BYV1-0009436. Matrix AGXT2 also clears asymmetric dimethylarginine.

PMID 20018850 (Rodionov 2010, human AGXT2 cloned from kidney and
expressed in COS-7 and endothelial cells, abstract read) places human
AGXT2 in mitochondria, after a 41-residue cleaved presequence, and
shows that overexpression lowers ADMA in plasma and liver and protects
nitric oxide production from ADMA. The alanine:glyoxylate limb of that
study is in l03_agxt2_gly and the R-BAIBA limb in l03_agxt2. The ADMA
substrate was missing.

PMID 26403849 (Monne 2015, reconstituted human SLC25A2 in liposomes,
abstract read) states that ADMA is generated in cells and in
mitochondria when proteins with dimethylated arginines are degraded,
and that SLC25A2 carries ADMA across the inner membrane in both
directions. It proposes export from mitochondria lacking AGXT2 and
import where AGXT2 metabolizes it. The carrier is not modeled here, so
matrix ADMA is a conditional pool with no default source.

Here matrix ADMA donates its amino group to the same PLP sites that
alanine uses in l03_agxt2_gly, leaving the keto acid DMGV and the PMP
form. The existing limbs then pass that amino group to glyoxylate,
giving glycine for l03_gldc, or to methylmalonate semialdehyde, giving
R-BAIBA. Another component therefore sees an ADMA load compete with
alanine for the PLP form: at the same alanine supply, less of the
enzyme is in the PLP state, so pyruvate formation falls while glycine
and BAIBA formation continues from the ADMA nitrogen.

The nitric oxide consequence reported in PMID 20018850 needs cytosolic
ADMA and an inhibited NOS rate law, neither of which exists here, so it
is named and not implemented. The DMGV product has no consumer and is
not degraded. Amino groups are conserved: ADMA consumed equals DMGV
formed, and each PLP-to-PMP step carries one nitrogen onward. ADMA
starts empty, so the default cell is unchanged.

Measured context, not mapped to U: AGXT2 7.04e5 copies per hepatocyte
(Niu PMID 35579278 row 8790) and half-lives 263.452 and 269.433 h
(Mathieson PMID 29449567 row 6706), total protein, with replacement
left in l03_agxt2. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_agxt2 import active as plp
from runs.contributions.l03_agxt2_gly import pmp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class AdmaTransamination(Component):
    source = (
        "PMID 20018850 for the substrate and the direction in human "
        "mitochondria; it reports no rate in these units. Assumed: the "
        "0.6/(U T) half-step of l03_agxt2_gly, so ADMA and alanine "
        "donate at equal coefficients and compete only through their "
        "amounts. One nitrogen per ADMA, with both methyl groups kept on "
        "the DMGV product. Bound PMP is protected, as in that module. "
        "No reverse transfer from DMGV. PLP sites are read and returned "
        "by the existing PMP limbs."
    )
    plp: Stock = reads_amount(U)
    pmp: Stock = reads_amount(U)
    adma: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    k = parameter(0.6 / (U * T), nonnegative=True)
    accept = cycle(rate=k * plp * adma,
                   per_cycle=[move(1, plp, pmp), move(1, adma, keto)], publish_extent=True)


adma = cell.stock(matrix, "matrix_asymmetric_dimethylarginine", U)
keto = cell.stock(matrix, "dimethylguanidino_valerate", U)
parts: tuple[Component, ...] = (
    AdmaTransamination(plp=plp, pmp=pmp, adma=adma,
                       keto=keto).named("l03b_agxt2_adma_transamination"),
    Access(pool=adma).named("l03b_matrix_adma_access"),
)
# PLP and PMP sites keep their policies in l03_agxt2 and l03_agxt2_gly.
# Illustrative: add an ADMA pulse at fixed alanine and glyoxylate and
# compare pyruvate formation with glycine and BAIBA formation.
start: dict[Stock, Quantity] = {adma: 0 * U, keto: 0 * U}
