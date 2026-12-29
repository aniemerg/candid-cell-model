"""R-HSA-2465883. PMID 2430969 reports similar binding of human
plasma vitronectin to several native collagen types on coated surfaces.
Select an accessible C-cleaved type I equivalent, alpha112 protomer or
VI tetramer. Treat initial capture as stable over this interval, moving
the collagen unit out of free turnover and assembly pools.

Each deposited vitronectin exposes one matrix contact to competition
between PAI-1 and alphaVbeta3. The retained stocks count collagen
backbones only. Count vitronectin in mobile, available and occupied
contact stocks without adding deposited backbones again. Assume
1/(U T) capture across partners and 3/T mobile access.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_col4a1 import secreted as iv
from runs.contributions.l02_col6 import secreted as vi
from runs.contributions.l02_vtn import vtn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MobileVitronectin(Component):
    source = "Share three free pools per T across all extracellular collagen families."
    mobile: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(mobile, capacity=limit * mobile, grant=proportional)


class VitronectinDeposition(Component):
    source = __doc__
    mobile: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    held_first: Stock = reads_amount(U)
    held_second: Stock = reads_amount(U)
    held_third: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    bind_first = cycle(rate=capture * mobile * first,
                   per_cycle=[move(1, mobile, sites), move(1, first, held_first)], publish_extent=True)
    bind_second = cycle(rate=capture * mobile * second,
                    per_cycle=[move(1, mobile, sites), move(1, second, held_second)], publish_extent=True)
    bind_third = cycle(rate=capture * mobile * third,
                    per_cycle=[move(1, mobile, sites), move(1, third, held_third)], publish_extent=True)


mobile, held_first, held_second, held_third = states = tuple(
    cell.stock(cytosol, "extracellular_vtn_" + label, U)
    for label in ("mobile", "retained_i", "retained_iv", "retained_vi")
)
route = VitronectinDeposition(mobile=mobile, sites=vtn, first=collagen, second=iv, third=vi,
                              held_first=held_first, held_second=held_second, held_third=held_third)
parts: tuple[Component, ...] = (MobileVitronectin(mobile=mobile), route)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
