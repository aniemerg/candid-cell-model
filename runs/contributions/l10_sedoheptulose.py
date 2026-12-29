"""MAR04355. Trace hepatic route from TPI1 and TALDO1 products.

One DHAP and one E4P supply all seven carbons and both phosphates.
With hepatic FBP1, one phosphate returns as Pi and the other remains
on S7P for TALDO1 or reverse TKT. A competing reverse cleavage restores
both precursors. No separate enzyme supply. Buffer water and Mg.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_pfkfb4 import f26bp
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l08_glycolysis import pfkl
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldob import active as aldob, f1p
from runs.contributions.l10_fbp1 import active as fbp1
from runs.contributions.l10_fbp2 import dhap, fbp, f6p
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_shpk import e4p, s7p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HepaticHeptose(Component):
    source = (
        "PMID 4084320 rat liver cytosol. Assume human ALDOB and FBP1 "
        "share these activities at 10% of their main reaction scales. "
        "Borrow l10_aldob_return hexose competition and unit U quotient, "
        "l10_fbp1 AMP and F2,6BP inhibition. Neglect reciprocal effects "
        "of low heptose concentrations."
    )
    aldolase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    triose: Stock = reads_amount(U)
    tetrose: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hexose: Stock = reads_amount(U)
    fructose: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    exchange = parameter(0.1 / T, nonnegative=True)
    hydrolysis = parameter(0.05 / T, nonnegative=True)
    # MAR04567, PMID 4084320 also identifies the PFK route.
    # Borrow ATP activation and inhibition of l08_glycolysis,
    # assume 10% dilute efficiency and 1 U F6P competition.
    # When FBP1 returns S7P the pair uses ATP with no net C7 loss.
    phosphorylation = parameter(0.1 / (U * T), nonnegative=True)
    trap = cycle(
        rate=phosphorylation * kinase * mono * atp / (atp + 0.5 * U)
             / (1 + atp / (2 * U)) / (1 + competitor / (1 * U)),
        per_cycle=[spend(1, mono), spend(1, atp), form(1, bis), form(1, adp)], publish_extent=True,
    )
    _available = exchange * aldolase / (1 * U + hexose + fructose + bis)
    join = cycle(rate=_available * triose * tetrose / (1 * U),
                 per_cycle=[spend(1, triose), spend(1, tetrose), form(1, bis)], publish_extent=True)
    split = cycle(rate=_available * bis,
                  per_cycle=[spend(1, bis), form(1, triose), form(1, tetrose)], publish_extent=True)
    dephosphorylate = cycle(
        rate=hydrolysis * phosphatase * bis / (0.27 * U + 2.7 * regulator + hexose + bis)
        * (1 * U) / (1 * U + amp),
        per_cycle=[spend(1, bis), form(1, mono), form(1, pi)], publish_extent=True,
    )


sbp = cell.stock(cytosol, "sedoheptulose_1_7_bisphosphate", U)
route = HepaticHeptose(aldolase=aldob, phosphatase=fbp1, triose=dhap, tetrose=e4p,
                       kinase=pfkl, atp=atp_c, adp=adp_c, competitor=f6p,
                       bis=sbp, mono=s7p, pi=phosphate_c, hexose=fbp, fructose=f1p,
                       regulator=f26bp, amp=amp)
parts: tuple[Component, ...] = (route, Access(pool=sbp).named("sedoheptulose_bisphosphate_access"))
start: dict[Stock, Quantity] = {sbp: 0 * U}
