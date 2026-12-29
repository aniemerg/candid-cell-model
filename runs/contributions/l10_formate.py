"""Resolve the carbon transfer in Human-GEM MAR08758 using human
cofactor specificity. P11586 MTHFD1 activates free formate with ATP.
O75891 ALDH1L1 oxidizes the bound carbon with NADP+. No direct NADH
credit. At fixed CYP51A1 formate compare GART delivery against CO2.
Each activation consumes one ATP and traps one THF until release by
either consumer. Include methenyl-THF in the carbon balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_lss import formate
from runs.contributions.l05_shmt1 import thf
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_aasdhppt import enzyme as ppt, mg_in, coa, pap
from runs.contributions.l06_mthfs import donor, mthfd1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FormateCapture(Component):
    source = (
        "UniProt P11586 EC 6.3.4.3 and O75891 EC 1.5.1.6. See "
        "PMC4891982 on folate-dependent NADPH. Assume ATP-driven "
        "net ligation, dilute 1/T unit turnover for both domains "
        "comparable to GART in l06_mthfs. Buffer water and protons."
    )
    ligase: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    exhaust: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=capture * ligase * carbon * free * atp,
                 per_cycle=[spend(1, carbon), move(1, free, loaded), move(1, atp, adp),
                            form(1, pi)], publish_extent=True)
    oxidize = cycle(rate=release * oxidase * loaded * oxidized,
                    per_cycle=[move(1, loaded, free), move(1, oxidized, reduced),
                               form(1, exhaust)], publish_extent=True)


class FormylDehydrogenaseLoading(Component):
    source = (
        "MAR04336, PMID 19933275 human PPT activates apo-FDH. Count "
        "competent sites in preassembled ALDH1L1 tetramers. One CoA "
        "supplies each phosphopantetheine arm, releasing one PAP for "
        "BPNT1. Assume independent sites. Borrow l06_aasdhppt's ACP "
        "CoA and Mg midpoints (1 and 1.76 U) and 1/T activity. Compare "
        "GART use of formyl-THF at matched apo delivery as Mg varies."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    magnesium: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    install = cycle(
        rate=turnover * enzyme * bare / (1 * U + bare) * donor / (1 * U + donor)
        * magnesium / (1.76 * U + magnesium),
        per_cycle=[move(1, donor, released), move(1, bare, complete)], publish_extent=True,
    )


apo = cell.stock(cytosol, "apo_aldh1l1", U)
active = cell.stock(cytosol, "holo_aldh1l1", U)
parts: tuple[Component, ...] = (
    FormateCapture(ligase=mthfd1, oxidase=active, carbon=formate, free=thf, loaded=donor,
                   atp=atp_c, adp=adp_c, pi=phosphate_c, oxidized=nadp, reduced=nadph, exhaust=gas),
    Access(pool=formate).named("cytosolic_formate_access"),
    Access(pool=donor).named("ten_formyl_thf_access"),
    FormylDehydrogenaseLoading(enzyme=ppt, bare=apo, complete=active, donor=coa,
                              released=pap, magnesium=mg_in),
    Access(pool=apo).named("apo_aldh1l1_access"),
    synthesis(apo, 0 * U / T, source="Optional unmodified ALDH1L1 site supply."),
    degradation(apo, 0.1 / T, source="Assume the same lifetime before loading."),
    degradation(active, 0.1 / T, source="Borrow MTHFD1 mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {apo: 0 * U, active: 0 * U}
