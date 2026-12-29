"""Human-GEM MAR01378 assigns two H per glucose. PMID 8063771
cloned SGLT1 in oocytes supports proton-driven sugar uptake without
Na. At -50 mV alpha-methyl-D-glucoside apparent affinity was 20 mM
in proton mode. Borrow this for glucose at 5 mM/U, recognizing both
substrate and voltage changes. Proton stoichiometry follows the model.

At low Na compare cytosolic glucose trapping with different proton
partitions. The existing sodium-mode requests remain. Count two H per
glucose in this branch and two Na per glucose in l10_sglt1. Include
MCT1 when tallying proton equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_sglt1 import active, glucose, outside, sodium_in, sodium_out


class ProtonSugar(Component):
    source = (
        "Assume equal volumes and zero voltage. Restrict this mode "
        "to the approximate sodium-free fraction with a common 1 U "
        "Na scale. Buffered H has no free-concentration mapping. "
        "Use 1 U H reference and GLUT1 1/T turnover as placeholders."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _vacant = (1 * U) / (1 * U + ni + no)
    _in = ho * ho * go
    _out = hi * hi * gi
    _rate = turnover * carrier * _vacant * _vacant / (4 * U * U * U + _in + _out)
    inward = cycle(rate=_rate * _in, per_cycle=[move(1, go, gi), move(2, ho, hi)], publish_extent=True)
    outward = cycle(rate=_rate * _out, per_cycle=[move(1, gi, go), move(2, hi, ho)], publish_extent=True)


route = ProtonSugar(carrier=active, ni=sodium_in, no=sodium_out, hi=h_in, ho=h_out, gi=glucose, go=outside)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
