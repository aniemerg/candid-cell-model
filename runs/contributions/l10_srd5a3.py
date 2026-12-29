"""Trace a separate supplied ER polyprenal cohort into shared dolichyl phosphate.

Q9H8P0 GO:0160198 IDA 689348, RHEA:80727. PMID 38821050 biochemical
reconstitution assigns polyprenal to SRD5A3 and dolichal to DHRSX.
Each step spends one NADPH. Start after the initial DHRSX oxidation.
Human DOLK UniProt Q9UPQ8 supplies CTP specificity. Assume cytosolic
cofactor access and buffered protons. l02_dolichol.processing remains
the lumped route for de novo chains only. No chain is spent twice.
For a resolved comparison supply polyprenal, NADPH and CTP without FPP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarrierStep(Component):
    source = (
        "Forward 1:1 cofactor accounting. Assume one T per step at unit "
        "substrates and active enzyme, matching the scale of l02_dolichol."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * lipid * donor,
        per_cycle=[spend(1, lipid), spend(1, donor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


srd5a3, dhrsx, dolk, polyprenal, dolichal, dolichol = (
    cell.stock(cytosol, "er_" + name, U)
    for name in ("active_srd5a3", "active_dhrsx", "active_dolk", "polyprenal", "dolichal", "dolichol")
)
cdp = cell.stock(cytosol, "cdp", U)
reduce_bond = CarrierStep(enzyme=srd5a3, lipid=polyprenal, product=dolichal,
                          donor=nadph, spent=nadp).named("reduce_polyprenal")
reduce_aldehyde = CarrierStep(enzyme=dhrsx, lipid=dolichal, product=dolichol,
                              donor=nadph, spent=nadp).named("reduce_dolichal")
phosphorylate = CarrierStep(enzyme=dolk, lipid=dolichol, product=dol_p,
                            donor=ctp, spent=cdp).named("phosphorylate_dolichol")
parts: tuple[Component, ...] = (
    reduce_bond, reduce_aldehyde, phosphorylate,
    *(part for enzyme in (srd5a3, dhrsx, dolk) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced ER maturation."),
        degradation(enzyme, 0.1 / T, source="Assume mean active lifetime 10 T."),
    )),
)
# Optional starting cohort with no products and equal illustrative enzyme stocks.
start: dict[Stock, Quantity] = {
    srd5a3: 1 * U, dhrsx: 1 * U, dolk: 1 * U, polyprenal: 0 * U, dolichal: 0 * U,
    dolichol: 0 * U, cdp: 0 * U,
}
