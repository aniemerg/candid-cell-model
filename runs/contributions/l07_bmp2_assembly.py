"""BMP2 recruits spare surface chains into the competent receptor pool.

P12643 PMID 10880444 distinguishes high-affinity BMPR1A and weaker
BMPR2 contacts on dimeric BMP2 with two copies of each epitope.
Select type I first as one possible assembly path. Use paired BMPR2
as in the BMP9 branch and require both ALK3 chains before priming.
After priming retain the tetramer through ligand exchange as an
existing competent unit over the short pulse. Preserve the original
preassembled population, with no extra ligand or SMAD transfer rule.

At fixed BMP2 and ALK3 compare limiting and available BMPR2 pairs.
Incomplete capture can divert ligand from preassembled units, whereas
completed assembly feeds both SMAD1 and SMAD9. Count one ligand in
each intermediate, one ALK3 at first capture then two, one BMPR2 pair
from docking onward and two priming marks per new competent unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_bmpr1a import free
from runs.contributions.l05_bmpr2 import pair
from runs.contributions.l06_sostdc1 import bmp2, bound, atp_c, adp_c
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BmpAssembly(Component):
    source = (
        "Borrow BMP2 encounter 1/(U T) per available site. Assume "
        "2 T type I vs 1 T type II residence to encode affinity rank "
        "only. Borrow BMPR2-ALK1 priming at 1/T with unit ATP, one "
        "effective phosphate per ALK3. No mixed receptor pairs."
    )
    ligand: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    poised: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    undock = parameter(1 / T, nonnegative=True)
    prime = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=2 * on * ligand * chain, per_cycle=[move(1, ligand, single), spend(1, chain)])
    escape = cycle(rate=off * single, per_cycle=[move(1, single, ligand), form(1, chain)])
    fill = cycle(rate=on * single * chain, per_cycle=[move(1, single, double), spend(1, chain)])
    lose = cycle(rate=2 * off * double, per_cycle=[move(1, double, single), form(1, chain)])
    dock = cycle(rate=on * double * second, per_cycle=[move(1, double, poised), spend(1, second)])
    leave = cycle(rate=undock * poised, per_cycle=[move(1, poised, double), form(1, second)])
    activate = cycle(rate=prime * poised * donor,
                     per_cycle=[move(1, poised, active), move(2, donor, spent)], publish_extent=True)


single, double, poised = states = tuple(cell.stock(cytosol, key, U) for key in (
    "bmp2_one_alk3", "bmp2_two_alk3", "bmp2_alk3_bmpr2_unprimed",
))
parts: tuple[Component, ...] = (
    BmpAssembly(ligand=bmp2, chain=free, second=pair, single=single, double=double,
                poised=poised, active=bound, donor=atp_c, spent=adp_c),
    *(RemodelerAccess(pool=s).named(f"bmp2_assembly_access_{i}") for i, s in enumerate(states)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
