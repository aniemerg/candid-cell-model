"""Human-GEM MAR11418. PMID 15870078 hCNT3 oocyte transport
supports one proton per nucleoside in sodium-free medium and two
cations in sodium mode. Model the two limiting populations only.
Keep l11_cnt3's sodium branch and use the fraction with neither
external sodium site occupied for H-only exchange. Omit mixed states.

MAR11395. PMID 20495821 compares natural nucleosides in H and
Na modes in oocytes. Assume adenosine competes at equal H-mode
affinity to uridine, without transferring Na-mode selectivity.
Compare ADK and UCK1 extents with changing CD73 supply. Count
adenosine on both sides plus ADA2 and ADK consumption.

MAR11397. Apply the same assumed H-mode affinity to cytidine.
Compare CMP release to subsequent UCK2 recapture and CDA uridine
formation at low sodium. Include cytidine on both sides in the balance.

Compare UCK1 substrate during an external acid pulse at low bath Na.
Sum uridine across both pools including downstream products. Each net
H-mode uptake moves a proton inward, independent of pump ATP usage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_ent1 import adenosine, cyt
from runs.contributions.l10_nt5e import cytidine as external_c
from runs.contributions.l11_nt5c3a import cytidine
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
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _vacant = (1 * U) / (1 * U + na)
    _capacity = turnover * active * _vacant * _vacant
    _rate = _capacity / (0.0216 * U * U + (ui + ci + ai) * hi + (uo + co + ao) * ho)
    enter = cycle(rate=_rate * uo * ho, per_cycle=[move(1, uo, ui), move(1, ho, hi)], publish_extent=True)
    leave = cycle(rate=_rate * ui * hi, per_cycle=[move(1, ui, uo), move(1, hi, ho)], publish_extent=True)
    capture = cycle(rate=_rate * ao * ho, per_cycle=[move(1, ao, ai), move(1, ho, hi)],
                    publish_extent=True)
    release = cycle(rate=_rate * ai * hi, per_cycle=[move(1, ai, ao), move(1, hi, ho)],
                    publish_extent=True)
    cytidine_in = cycle(rate=_rate * co * ho, per_cycle=[move(1, co, ci), move(1, ho, hi)],
                      publish_extent=True)
    cytidine_out = cycle(rate=_rate * ci * hi, per_cycle=[move(1, ci, co), move(1, hi, ho)],
                       publish_extent=True)


route = ProtonMode(active=carrier, na=sodium_out, ui=uridine, uo=bath,
                   ai=cyt, ao=adenosine, ci=cytidine, co=external_c,
                   hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
