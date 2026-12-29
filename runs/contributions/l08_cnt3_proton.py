"""Human-GEM MAR11418. PMID 15870078 hCNT3 oocyte transport
supports one proton per nucleoside in sodium-free medium and two
cations in sodium mode. Model the two limiting populations only.
Keep l11_cnt3's sodium branch and use the fraction with neither
external sodium site occupied for H-only exchange. Omit mixed states.

Compare UCK1 substrate during an external acid pulse at low bath Na.
Sum uridine across both pools including downstream products. Each net
H-mode uptake moves a proton inward, independent of pump ATP usage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l11_cnt3 import carrier, sodium_out, bath, uridine


class ProtonMode(Component):
    source = (
        "Borrow CNT3 1 U Na scale, 1/T turnover and 0.0216 U uridine "
        "midpoint from the sodium mode. H-only affinity is uncertain. "
        "Use 1 U H reference, equal volumes, zero voltage and symmetric "
        "competition. Restrict to negligible thymidine."
    )
    active: Stock = reads_amount(U)
    na: Stock = reads_amount(U)
    ui: Stock = reads_amount(U)
    uo: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _vacant = (1 * U) / (1 * U + na)
    _capacity = turnover * active * _vacant * _vacant
    _rate = _capacity / (0.0216 * U * U + ui * hi + uo * ho)
    enter = cycle(rate=_rate * uo * ho, per_cycle=[move(1, uo, ui), move(1, ho, hi)], publish_extent=True)
    leave = cycle(rate=_rate * ui * hi, per_cycle=[move(1, ui, uo), move(1, hi, ho)], publish_extent=True)


route = ProtonMode(active=carrier, na=sodium_out, ui=uridine, uo=bath, hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
