"""PMID 18297113. NEK2A-mediated HEC1 Ser165 phosphorylation
increased NDC80 microtubule affinity in vitro. Extend the shared
mitotic checkpoint pulse with an affinity-dependent increment to
successful engagement. Vary NEK2 at matched spindle polymer and
compare MAD2:CDC20 and CKAP5 protection. Each successful encounter
moves one intact KMN, releasing one dynactin and one phosphate.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_knl import attached, dynactin, capture
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_nek2 import marked
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c


class AffinityIncrement(Component):
    source = (
        "Assume rapid contacts on an excess spindle lattice after "
        "envelope breakdown. Approximate the additional productive "
        "fraction by the difference in occupancies at illustrative "
        "half amounts 0.5 U and 1 U. This vanishes at both zero and "
        "saturation. Preserve l07_nek2 background and reset timing."
    )
    substrate: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    _increment = tracks * half / ((tracks + half) * (2 * tracks + half))
    capture_extra = cycle(rate=capture.engagement * substrate * _increment,
                          per_cycle=[move(1, substrate, engaged), form(1, motor), form(1, pi)],
                          publish_extent=True)


parts: tuple[Component, ...] = (
    AffinityIncrement(substrate=marked, tracks=polymer, engaged=attached, motor=dynactin, pi=phosphate_c),
    Access(pool=marked).named("hec1_s165p_access"),
)
start: dict[Stock, Quantity] = {}
