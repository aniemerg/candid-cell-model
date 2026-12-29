"""MAR04509 RHEA:40596. Compare free C12 acid with adipate at
fixed imported C12 monoester. Three complete turns consume three
O2, three NAD+ and three local CoA, returning three acetyl-CoA,
peroxide and NADH equivalents alongside C6. Hydrolysis recovers one
additional ester-bound CoA. No direct passage of cytosolic ester.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, reads_amount
from runs.contributions import l06_c26 as ref
from runs.contributions import l06_adipoyl as terminal
from runs.contributions.l10_dha import acaa1, acetyl, acox1, processed, local, oxygen, peroxide, peroxisome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class DiacidOxidation(Component):
    source = (
        "PMID 34110423 human HEK293 dicarboxylate shortening. ACOX1 "
        "with HSD17B4 and ACAA1 selected from overlapping activities. "
        "Borrow l06_c26 dilute unit scales for both ACOX1 forms and "
        "3R intermediates. No claim of equal measured chain preference."
    )
    intact: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    oxidize = cycle(rate=local.production * (intact + mature) * ester * gas,
                    per_cycle=[move(1, ester, enoyl), move(1, gas, oxidant)], publish_extent=True)


class DiacidHydrolysis(terminal.AdipateRelease):
    source = (
        "MAR04509. Borrow C6 dicarboxylate ACOT8 rate 1/(U T) and "
        "1 U CoASH inhibition, PMID 16141203. Low total ester load."
    )


def stock(name):
    return cell.stock(peroxisome, name, U)


c12, c10, c8, acid = (stock(name) for name in (
    "dodecanedioyl_coa", "sebacoyl_coa", "suberoyl_coa", "dodecanedioate",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in (c12, c10, c8, acid)}
parts: tuple[Component, ...] = (
    DiacidHydrolysis(enzyme=terminal.active, substrate=c12, acid=acid, coa=terminal.coa),
)
for length, ester, product in ((12, c12, c10), (10, c10, c8), (8, c8, None)):
    label = f"perox_diacid_c{length}"
    enoyl, hydroxy = stock(label + "_trans2_coa"), stock(label + "_3r_hydroxy_coa")
    start.update({enoyl: 0 * U, hydroxy: 0 * U})
    keto = terminal.keto
    if product is not None:
        keto = stock(label + "_3_oxo_coa")
        start[keto] = 0 * U
        parts += (terminal.DicarboxylateSplit(
            enzyme=acaa1, keto=keto, free=terminal.coa, c2=acetyl, shorter=product,
        ).named(label + "_thiolysis"),)
    parts += (
        Access(pool=ester).named(label + "_ester_access"),
        DiacidOxidation(intact=acox1, mature=processed, ester=ester, enoyl=enoyl,
                        gas=oxygen, oxidant=peroxide).named(label + "_oxidation"),
        ref.StraightChainHydration(full=ref.dbp.active, hydratase=ref.hyd, dehydrogenase=ref.dh,
                                   enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                                   nad=ref.dbp.nad, nadh=ref.dbp.nadh).named(label + "_middle"),
    )
