"""R-HSA-1497866, peroxynitrite oxidises BH4 to the BH3 radical.
l06_bh4_ascorbate put that oxidation on superoxide and said why:
peroxynitrite was not a stock of this cell. It can be, from two pools
the cell already has, so this adds it and gives that step its named
oxidant.

What limits the step: nitric oxide (l02_cygb, the eNOS and nNOS
product, also read by soluble guanylate cyclase in l06_gucy1a1) and
cytosolic superoxide (l03_sod1), which SOD1 competes for. How that
changes the next use of the product: every peroxynitrite made costs one
NO that cannot reach guanylate cyclase and one superoxide that SOD1 did
not dismutate, and the BH3 radical it leaves is then rescued by
ascorbate (l06_bh4_ascorbate) or labile iron (l06_bh4_iron) or lost to
the quinonoid form. That is the uncoupling loop: NOS activity makes the
oxidant that takes its own cofactor, and the cofactor that is not
rescued leaves less BH4 for pterin capture in l07_klf2.

Peroxynitrite that oxidises nothing isomerises to nitrate, joining the
same cytosolic nitrate the cytoglobin reaction of l02_cygb fills, one
per peroxynitrite.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cygb import nitrate, nitric_oxide
from runs.contributions.l03_sod1 import radical as superoxide
from runs.contributions.l05_spr import bh4
from runs.contributions.l06_bh4_ascorbate import radical
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeroxynitriteBranch(Component):
    source = (
        "PMID 12692136 (Kuzkaya 2003, purified components): "
        "peroxynitrite oxidises BH4 to the BH3 radical and ascorbate "
        "does not prevent that oxidation, only the loss that follows, "
        "as recalled and not re-read here. Measured elsewhere and used "
        "only as an ordering: the NO plus superoxide reaction is "
        "near diffusion-limited and faster than SOD1 dismutation, so "
        "formation is written at 10/(U T), tenfold the dilute radical "
        "scale this cell uses, against the SOD1 law on the same pool. "
        "Assumed: 1/(U T) oxidation of BH4, the same coefficient the "
        "superoxide stand-in uses in l06_bh4_ascorbate, so replacing "
        "the oxidant does not change that step's scale; one radical "
        "per peroxynitrite consumed; and 1/T isomerisation of the "
        "rest. All three are replaceable. The other targets of "
        "peroxynitrite, including thiols and tyrosine nitration, are "
        "left out, not set to zero, so this overstates how much of it "
        "reaches BH4."
    )
    gas: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrate_pool: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    formation = parameter(10 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    isomerization = parameter(1 / T, nonnegative=True)
    form_oxidant = cycle(rate=formation * gas * oxidant,
                         per_cycle=[spend(1, gas), spend(1, oxidant), form(1, product)],
                         publish_extent=True)
    decay = flow(source=product, target=nitrate_pool, rate=isomerization * product,
                 publish_total=True)
    oxidize = cycle(rate=oxidation * product * cofactor,
                    per_cycle=[spend(1, product), move(1, cofactor, radical)],
                    publish_extent=True)


product = cell.stock(cytosol, "peroxynitrite", U)
parts: tuple[Component, ...] = (
    PeroxynitriteBranch(gas=nitric_oxide, oxidant=superoxide, product=product,
                        nitrate_pool=nitrate, cofactor=bh4,
                        radical=radical).named("l06_peroxynitrite_branch"),
    Access(pool=product).named("l06_peroxynitrite_access"),
)
start: dict[Stock, Quantity] = {product: 0 * U}
