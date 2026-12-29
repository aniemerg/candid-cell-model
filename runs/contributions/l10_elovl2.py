"""MAR02497 RHEA:36492. Compare EPA-CoA and DPA-CoA pulses at
equal chain count against FASN output. Each completed ER round
takes one malonyl-CoA, frees CoA and CO2 and oxidizes two NADPH.
The five cis bonds shift by two positions per round, ending at
9,12,15,18,21 on C24. No automatic desaturation or DHA production.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_fasn import malonyl
from runs.contributions.l02_hacd1 import tecr
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l10_elovl5 import AdrenoylFormation
from runs.contributions.l12_hsd17b12 import ElongationMiddleSteps, hsd, hacd2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OmegaThreeExtension(AdrenoylFormation):
    source = (
        "PMID 12371743 human ELOVL2 supports both C20 and C22 PUFA "
        "extension. PMID 23873268 rat comparison supports ELOVL2 "
        "selection for DPA over ELOVL5. Borrow l10_elovl5 dilute "
        "1/T rates at unit inputs in both rounds, assuming rapid access "
        "to HSD17B12, HACD2 and TECR. Buffer water and protons."
    )


active = cell.stock(cytosol, "er_active_elovl2", U)
epa = cell.stock(cytosol, "eicosapentaenoyl_coa", U)
dpa = cell.stock(cytosol, "docosapentaenoyl_n3_coa", U)
product = cell.stock(cytosol, "tetracosapentaenoyl_n3_coa", U)


def elongate(length, chain, end):
    keto, hydroxy, trans = (
        cell.stock(cytosol, f"er_{stage}_c{length}_n3_coa", U)
        for stage in ("oxo3_pentaene", "hydroxy3r_pentaene", "trans2_hexaene")
    )
    outer = OmegaThreeExtension(
        elongase=active, reductase=tecr, chain=chain, extender=malonyl, keto=keto,
        free=coa, co2=gas, trans=trans, product=end, donor=nadph, spent=nadp,
    ).named(f"elovl2_c{length}")
    middle = ElongationMiddleSteps(
        reductase=hsd, dehydratase=hacd2, reduced=nadph, oxidized=nadp,
        keto=keto, hydroxy=hydroxy, enoyl=trans,
    ).named(f"elovl2_middle_c{length}")
    return (outer, middle), {keto: 0 * U, hydroxy: 0 * U, trans: 0 * U}


first, c22 = elongate(22, epa, dpa)
second, c24 = elongate(24, dpa, product)
parts: tuple[Component, ...] = (
    *first, *second,
    synthesis(active, 0.1 * U / T, source="Assume matched ELOVL2 and ELOVL5 supply."),
    degradation(active, 0.1 / T, source="Borrow 10 T model lifetime. ELOVL5 hours are paralog-specific."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, epa: 0 * U, dpa: 0 * U, product: 0 * U, **c22, **c24,
}
