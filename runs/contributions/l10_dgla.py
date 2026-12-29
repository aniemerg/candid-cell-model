"""MAR02378 RHEA:39320. Compare CPT1 and FADS1 delivery at fixed
activated linoleate. FADS2 creates cis-6,9,12 C18. ELOVL5 adds two
carbons, leaving cis-8,11,14 on C20 after TECR removes trans-2.
Consume one oxygen and one NADH on desaturation, one malonyl-CoA
and two NADPH on elongation. One CO2 and one free CoA return.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_fads1 import dgla
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_fasn import malonyl
from runs.contributions.l02_hacd1 import tecr
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l03_linoleate_cpt import acyl
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_elovl5 import AdrenoylFormation, active
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l12_hsd17b12 import ElongationMiddleSteps, hsd, hacd2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LinoleoylDesaturation(Component):
    source = (
        "PMID 9867867 mammalian FADS2 and PMID 30293059 human ELOVL5 "
        "PUFA elongation. Assume rapid ER access and dilute loading, "
        "one NADH through implicit b5 reduction like l01_fads1 and "
        "1/T at unit site and substrate amounts including oxygen. "
        "Buffer water and protons."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * U * T), nonnegative=True)
    convert = cycle(rate=rate * sites * substrate * donor * oxidant,
                    per_cycle=[move(1, substrate, product), move(1, donor, spent), spend(1, oxidant)],
                    publish_extent=True)


fads2, gla, keto, hydroxy, trans = (
    cell.stock(cytosol, name, U) for name in (
        "er_active_fads2", "gamma_linolenoyl_coa", "er_3_oxo_dgla_coa",
        "er_3r_hydroxy_dgla_coa", "er_trans2_c20_4_n6_coa",
    )
)
entry = LinoleoylDesaturation(sites=fads2, substrate=acyl, product=gla, donor=nadh, spent=nad, oxidant=oxygen)
# Borrow dilute arachidonoyl elongation rates without assuming chain preference.
outer = AdrenoylFormation(elongase=active, reductase=tecr, chain=gla, extender=malonyl,
                          keto=keto, free=coa, co2=gas, trans=trans, product=dgla,
                          donor=nadph, spent=nadp).named("dgla_outer")
middle = ElongationMiddleSteps(reductase=hsd, dehydratase=hacd2, reduced=nadph, oxidized=nadp,
                               keto=keto, hydroxy=hydroxy, enoyl=trans).named("dgla_middle")
parts: tuple[Component, ...] = (
    entry, outer, middle, Access(pool=acyl).named("cytosolic_linoleoyl_access"),
    synthesis(fads2, 0.05 * U / T, source="Assume balanced unit abundance as in FADS1."),
    degradation(fads2, 0.05 / T, source="Borrow FADS1 illustrative lifetime 20 T."),
)
start: dict[Stock, Quantity] = {fads2: 1 * U, gla: 0 * U, keto: 0 * U, hydroxy: 0 * U, trans: 0 * U}
