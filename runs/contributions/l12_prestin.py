"""Optional lateral outer hair cell surface, P58743 RHEA:72207.

Mistrik et al. PMC3528980 report weak mammalian exchange and voltage
changes consistent with 2:1 coupling. Use this as a conditional mode
at clamped zero voltage, equal reference volumes, ideal activities.
Omit mechanical motion. Each net chloride entering exports two bases
and moves one net negative charge out. Each ion is conserved across
the membrane. With high outside bicarbonate and low outside chloride,
adding prestin can supply CAD while returning chloride to SLC6A14.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc4a7 import outside
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrestinExchange(Component):
    source = __doc__
    motor: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    # Illustrate weak exchange at one tenth the DRA scale per active
    # protomer. Assume symmetric competition of fully loaded states.
    turnover = parameter(0.1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _out = co * bi * bi
    _in = ci * bo * bo
    _scale = turnover * motor / (half * half * half + _out + _in)
    export_base = cycle(rate=_scale * _out, per_cycle=[move(2, bi, bo), move(1, co, ci)],
                        publish_extent=True)
    import_base = cycle(rate=_scale * _in, per_cycle=[move(2, bo, bi), move(1, ci, co)],
                        publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc26a5", U)
parts: tuple[Component, ...] = (
    PrestinExchange(motor=carrier, ci=chloride_in, co=chloride_out, bi=bicarbonate, bo=outside),
    synthesis(carrier, 0 * U / T, source="Optional outer hair cell surface delivery."),
    degradation(carrier, 0.1 / T, source="Assume 10 T surface lifetime like SLC26A3."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
