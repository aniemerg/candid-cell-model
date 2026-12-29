"""Human-GEM 2.2.0 MAR03060 (CC BY 4.0), RHEA:78641.
Follow a separate imported saturated C26 ester. Compare acetyl-CoA
delivery to CRAT over ACOT4 inputs. Each 26 = 24 + 2 turn consumes
one free CoA, one oxygen and one NAD+, returning two thioesters,
peroxide and NADH. No transfer from the ER C26 pool assumed.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, flow, move, reads_amount
from runs.contributions import l10_dha as px
from runs.contributions.l06_hsd17b4_cut import dbp, dh, hyd
from runs.nuclear_inventory import cell


class StraightChainTurn(px.Shortening):
    source = (
        "P09110, PMID 1679347. Select mature ACAA1 for straight "
        "keto esters. Assume free ACOX1 forms and ACAA1 in dilute "
        "regime as for C24:6, cleavage 1/(U² T). Hepatocyte total "
        "half-lives in hours do not determine processed enzyme T."
    )


class StraightChainHydration(Component):
    source = (
        "P51659 RHEA:26526 and RHEA:32711. Use the l01_hsd17b4 "
        "hydration and NAD-dependent oxidation scales per accessible "
        "domain before and after separation by TYSND1. Water and "
        "protons buffered. Follow the 3R form only."
    )
    full: Stock = reads_amount(U)
    hydratase: Stock = reads_amount(U)
    dehydrogenase: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    hydrate = flow(source=enoyl, target=hydroxy,
                   rate=dbp.route.hydration * (full + hydratase) * enoyl)
    oxidize = cycle(rate=dbp.route.oxidation * (full + dehydrogenase) * hydroxy * nad,
                    per_cycle=[move(1, hydroxy, keto), move(1, nad, nadh)], publish_extent=True)


def turn(size, substrate, product):
    intermediates = tuple(cell.stock(px.peroxisome, f"{label}_c{size}_coa", U)
                          for label in ("trans_2", "3r_hydroxy", "3_oxo"))
    enoyl, hydroxy, keto = intermediates
    steps = (
        StraightChainTurn(intact=px.acox1, cut=px.processed, substrate=substrate, gas=px.oxygen,
                          trans=enoyl, oxidant=px.peroxide, thiolase=px.acaa1, oxo=keto,
                          free=px.coa, product=product, fragment=px.acetyl).named(f"px_c{size}_turn"),
        StraightChainHydration(full=dbp.active, hydratase=hyd, dehydrogenase=dh, enoyl=enoyl,
                               hydroxy=hydroxy, keto=keto, nad=dbp.nad,
                               nadh=dbp.nadh).named(f"px_c{size}_middle"),
    )
    return steps, intermediates


c26 = cell.stock(px.peroxisome, "hexacosanoyl_coa", U)
c24 = cell.stock(px.peroxisome, "tetracosanoyl_coa", U)
parts: tuple[Component, ...]
parts, intermediates = turn(26, c26, c24)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c26, c24, *intermediates)}
