"""A finite arginine pulse in an illustrative ARG1-expressing cell.

At 1 U arginine and 1 U free tRNA-Arg compare hydrolysis on and off.
Follow ATP use by RARS1 and accumulation of charged carrier. Ornithine
plus free and charged arginine counts the original pulse. Urea records
the second carbon-containing product. Matrix RARS2 stays separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicArginine(Component):
    source = (
        "P05089 row 125199 and PMC7337048, human ARG1 urea assay at "
        "pH 7.4. Borrow Michaelis-Menten form only. Assume half response "
        "at 1 U and 0.5 U/T hydrolysis there at unit metal-loaded ARG1. "
        "Water buffered. Human RARS1 EC 6.1.1.19, UniProt catalytic "
        "activity. Assume low occupancy, with charging as fast as "
        "hydrolysis at unit inputs and shared demand limited to 2/T."
    )
    hydrolase: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    urea: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(arg, capacity=ceiling * arg, grant=proportional)
    turnover = parameter(1 / T, nonnegative=True)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * hydrolase * arg / (arg + 1 * U),
        per_cycle=[spend(1, arg), form(1, orn), form(1, urea)],
        publish_extent=True,
    )
    charge = cycle(
        rate=activity * ligase * arg * free * atp,
        per_cycle=[spend(1, arg), spend(1, free), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


arg1 = cell.stock(cytosol, "active_arg1", U)
rars1 = cell.stock(cytosol, "active_rars1", U)
arginine = cell.stock(cytosol, "arginine", U)
ornithine = cell.stock(cytosol, "ornithine", U)
urea = cell.stock(cytosol, "urea", U)
free = cell.stock(cytosol, "free_trna_arg", U)
charged = cell.stock(cytosol, "arginyl_trna", U)
partition = CytosolicArginine(
    hydrolase=arg1, ligase=rars1, arg=arginine, orn=ornithine, urea=urea,
    free=free, charged=charged, atp=atp_c, amp=amp, ppi=ppi,
)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    partition,
    *(synthesis(e, 0.05 * U / T, source="Assume balanced supply at 1 U active enzyme.")
      for e in (arg1, rars1)),
    *(degradation(e, 0.05 / T, source="Borrow synthetic AARS1 lifetime of 20 T.")
      for e in (arg1, rars1)),
    SharedDraw(pool=charged).named("cytosol_arginyl_trna_shared_draw"),
)
start: dict[Stock, Quantity] = {
    arg1: 1 * U, rars1: 1 * U, arginine: 0 * U, ornithine: 0 * U,
    urea: 0 * U, free: 0 * U, charged: 0 * U,
}
