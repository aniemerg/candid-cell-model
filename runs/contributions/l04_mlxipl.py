"""Conditional feedback from cytosolic fructose to GLUT5 surface delivery.

Q9NP71 GO:0001216. Mouse intestinal studies (PMC7400734) support ChREBP
occupancy and transcriptional activation of Slc2a5 with fructose exposure.
PMID 14742444 supports MLX as partner in carbohydrate-responsive control.
Borrow this dependency for an optional human epithelial cohort. A fixed
amount of ChREBP–MLX means competent regulatory units, with partner
stoichiometry unresolved. Use current cytosolic fructose as a proxy for
intracellular carbohydrate signaling, without implying direct binding.

Use 1 U fructose, the initial KHK pulse, for half-maximal recruitment.
At saturation the 1/T hazard at unit factor and 0.5/T release match
l04_tead1. Reserve 0.01 U of the background weight. Pool translation
and trafficking into the existing GLUT5 supply. Transport can reverse
when cytosolic fructose exceeds the external amount.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_pax8 as pax, l10_khk as khk, l11_glut5 as transport
from runs.contributions import transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CarbohydrateResponse(Component):
    source = "Q9NP71. Require both a supplied competent activator and a carbohydrate signal."
    factor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=loading * factor * site * sugar / (sugar + 1 * U),
        per_cycle=[spend(1, factor), spend(1, site), form(1, bound)],
    )
    leave = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, factor), form(1, site)],
    )


class Glut5Template(mnt.MNTTemplate):
    source = "PMC7400734. Use the occupied SLC2A5 promoter contribution."


class Glut5Delivery(pax.NisSupply):
    source = "Assume 1/T effective GLUT5 delivery per active template."


factor = cell.stock(nucleus, "competent_mlxipl_mlx", U)
site = cell.stock(nucleus, "slc2a5_promoter", U)
bound = cell.stock(nucleus, "mlxipl_slc2a5", U)
message = cell.stock(cytosol, "slc2a5_mrna", U)
inactive = cell.stock(cytosol, "inactive_slc2a5_mrna", U)
occupancy = CarbohydrateResponse(factor=factor, site=site, bound=bound, sugar=khk.fructose)
template = Glut5Template(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=bound, message=message,
)
decay = tr.MessageDecay(message=message, inactive=inactive).named("slc2a5_decay")
delivery = Glut5Delivery(message=message, delivery=transport.supply.produce)
parts: tuple[Component, ...] = (occupancy, template, decay, delivery)
start: dict[Stock, Quantity] = {
    factor: 0 * U, site: 0.01 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U,
}
