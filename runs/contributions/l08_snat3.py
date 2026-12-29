"""SLC38A3 Q99624. Human SN1 in mammalian cells (PMID 10823827)
supports pH sensitivity and substrate competition. Select the coupled
glutamine mode RHEA:71127 and borrow the same stoichiometry for neutral
histidine from SNAT5. Omit uncoupled currents and other substrates.

At fixed external glutamine, a histidine pulse competes for import
and can reduce QARS1 charging. HARS1 gains substrate. Each net inward
amino acid flux moves one sodium in and one proton out. Count both
amino acid pools with their respective downstream sinks.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_snat1 import glutamine, outside
from runs.contributions.l08_snat5 import bath
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_carns1 import his
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SystemN(Component):
    source = (
        "Assume equal volumes and rapid symmetric competition with "
        "equal amino acid scales 0.3 U borrowed from SNAT1. Normalize "
        "sodium and proton occupations at 3 and 1 U as for SNAT5. "
        "Choose a shared turnover ceiling of 1/T."
    )
    carrier: Stock = reads_amount(U)
    qi: Stock = reads_amount(U)
    qo: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    half = parameter(0.3 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _in = no * pi
    _out = ni * po
    _capacity = turnover * carrier / (
        half * (3 * U * U + _in + _out) + (qo + ho) * _in + (qi + hi) * _out
    )
    uptake_q = cycle(rate=_capacity * _in * qo,
                     per_cycle=[move(1, qo, qi), move(1, no, ni), move(1, pi, po)], publish_extent=True)
    uptake_h = cycle(rate=_capacity * _in * ho,
                     per_cycle=[move(1, ho, hi), move(1, no, ni), move(1, pi, po)], publish_extent=True)
    release_q = cycle(rate=_capacity * _out * qi,
                      per_cycle=[move(1, qi, qo), move(1, ni, no), move(1, po, pi)], publish_extent=True)
    release_h = cycle(rate=_capacity * _out * hi,
                      per_cycle=[move(1, hi, ho), move(1, ni, no), move(1, po, pi)], publish_extent=True)


active = cell.stock(cytosol, "surface_snat3", U)
route = SystemN(carrier=active, qi=glutamine, qo=outside, hi=his, ho=bath, ni=sodium_in,
                no=sodium_out, pi=h_in, po=h_out)
parts: tuple[Component, ...] = (
    route, Access(pool=bath).named("extracellular_histidine_access"),
    synthesis(active, 0 * U / T, source="Optional basolateral SNAT3 pulse."),
    degradation(active, 0.1 / T, source="Borrow SNAT5 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
