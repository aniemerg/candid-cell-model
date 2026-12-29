"""Human-GEM 2.2.0 MAR20083 (CC BY 4.0), RHEA:41300.
At fixed ER CERS4 vary ACER3. Compare ACSL1 AMP formation
and sphingosine capture by SPHK1. Reacylation costs ATP to
AMP and PPi only on reactivation of the released oleate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_acer3_n9 as n9
from runs.contributions.l06_acsl1_oleate import oleate, oleoyl, coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OleoylTransfer(n9.C20Transfer):
    source = (
        "J Lipid Res S0022-2275(20)40497-3 CERS4 C18 preference. "
        "Extend to 9Z C18 as for the 11Z C20 cohort, dilute "
        "1/(U² T) across shared activated fatty acids."
    )


class OleateRelease(n9.er.UnsaturatedCeramidase):
    source = (
        "Q9NUN7 PMID 20068046. Assume C18:1 and C20:1 ceramides "
        "have the same 1/T turnover at unit ACER3 and rapid free "
        "oleate access to cytosol-facing ligases."
    )


ceramide = cell.stock(cytosol, "er_ceramide_c18_1", U)
parts: tuple[Component, ...] = (
    OleoylTransfer(synthase=n9.active, acyl=oleoyl, base=n9.sphingosine, product=ceramide, coa=coa).named("acer3_oleate_oleoyltransfer"),
    OleateRelease(enzyme=n9.er.active, substrate=ceramide, sphingoid=n9.sphingosine, acyl=oleate),
)
start: dict[Stock, Quantity] = {ceramide: 0 * U}
