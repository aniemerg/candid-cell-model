"""O60741. Human HCN1 homotetramers, PMID 28086084.
Use the approximate HCN family K:Na permeability ratio 4:1 discussed
there. Each ion moves independently with its own finite driving force,
without fixed coupling. Fixed hyperpolarized interval with cyclic
nucleotide occupancy folded into opening. No voltage or current output.

At equal Na and K totals compare Na/K pump demand for different HCN1
amounts. Each ion's total remains unchanged by channel transfer.
Count four chains per closed or open channel over one stable pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HcnOne(Component):
    source = (
        "Equal volumes with assumed exp(F Vm/RT)=1/16 for negative "
        "inside voltage. Use positive parts of the concentration "
        "difference weighted for this bias. Borrow Kv1.5 effective K "
        "permeability and assume equal opening and closing at 1/T."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    opening = parameter(1 / T, nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    bias = parameter(1 / 16, within=(0.001, 1))
    _k = permeability * opened
    _na = _k / 4
    gate = flow(source=closed, target=opened, rate=opening * closed)
    shut = flow(source=opened, target=closed, rate=closing * opened)
    na_in = flow(source=no, target=ni, rate=_na * downhill.of(no, bias * ni), publish_total=True)
    na_out = flow(source=ni, target=no, rate=_na * downhill.of(bias * ni, no), publish_total=True)
    k_in = flow(source=ko, target=ki, rate=_k * downhill.of(ko, bias * ki), publish_total=True)
    k_out = flow(source=ki, target=ko, rate=_k * downhill.of(bias * ki, ko), publish_total=True)


closed = cell.stock(cytosol, "surface_hcn1_closed", U)
opened = cell.stock(cytosol, "surface_hcn1_open", U)
route = HcnOne(closed=closed, opened=opened, no=sodium_out, ni=sodium_in, ko=potassium_out, ki=potassium_in)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U}
