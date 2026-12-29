"""Human-GEM MAR07718. Complete l03_slc29a3's export-only limit.
Q9BZD2 lists 2020 µM apparent uridine Km at pH 5.5. PMID 28729424
supports acid gating without proton cotransport. Assume the same
effective binding scale on both sides at 1 mM/U and equal volumes.
Assume reversibility for the lysosomal fraction only.

Compare UCK1 salvage after CNT1 entry as acid availability varies.
Without other reactions, total free uridine stays fixed and net
transport reverses when the two amounts cross. Keep ENT3 turnover
and its published outward total under l03_slc29a3 ownership.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, flow, parameter, reads_amount, reads_flow
from runs.contributions.l03_slc29a3 import active, lumen, release, uridine
from runs.contributions.l08_zinc import acid


class UridineEquilibration(Component):
    source = (
        "Symmetric occupancy in both directions. Assume half activation "
        "at 1 U acid and normalize to the 2 U starting acid level, without "
        "estimating pH. Match 0.1/(U T) dilute ENT3 slope in both directions."
    )
    carrier: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    acidity: Stock = reads_amount(U)
    original: Flow = reads_flow(U / T)
    half = parameter(2.02 * U, within=(0.001, 1000))
    slope = parameter(0.1 / (U * T), nonnegative=True)
    _gate = 1.5 * acidity / (1 * U + acidity) * half / (half + local + cyt)
    outward = control(target=original, replace=original.baseline * _gate)
    inward = flow(source=cyt, target=local, rate=slope * carrier * cyt * _gate, publish_total=True)


route = UridineEquilibration(carrier=active, local=lumen, cyt=uridine, acidity=acid,
                            original=release.export)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
