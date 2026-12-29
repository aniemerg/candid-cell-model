"""Long NSD3 engages nucleosomal H3K36.

Q9BZ95. Prefer the nucleosome-specific K36 assignment in PMID 33361816
over extrapolating RHEA:64448 K4 activity to nucleosomal substrates.
Supply only catalytically competent long isoform. Approximate accessible
linker contacts by the common open chromatin fraction. This does not
identify local DNA peeling with ATP-dependent opening. The proportional
mapping and a shared accessibility fraction for both marks are assumed.

At fixed SAM compare 0 and 0.5 U enzyme over matched accessible K36
pulses. Both transfers compete with NSD1 and NSD2. Follow me2 available
for DNMT3A recruitment versus KDM2A oxidation. Two transfers preserve
one position and spend two SAM, releasing two SAH. Protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l07_k36_cycle import me0
from runs.contributions.l07_kdm4a import me1, me2
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus


class Nsd3Transfer(Component):
    source = (
        "PMID 33361816. Distributive approximation, borrowing NSD1 "
        "0.5/T turnover and 1 U half-scales for accessible sites and SAM."
    )
    active: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    _z = ac.recruitable.of(zero, opened, closed)
    _m = ac.recruitable.of(mono, opened, closed)
    _scale = turnover * active / (1 * U + _z + _m) * donor / (1 * U + donor)
    first = cycle(rate=_scale * _z, per_cycle=[move(1, zero, mono), move(1, donor, spent)],
                  publish_extent=True)
    second = cycle(rate=_scale * _m, per_cycle=[move(1, mono, di), move(1, donor, spent)],
                   publish_extent=True)


active = cell.stock(nucleus, "active_long_nsd3", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = (
    Nsd3Transfer(active=active, zero=me0, mono=me1, di=me2, donor=sam,
                 spent=sah, opened=ac.opened, closed=ac.closed),
    pt.synthesis(active, 0 * U / T, source="Conditional long NSD3 pulse."),
    pt.degradation(active, 0.1 / T, source="Borrow NSD1 10 T effective lifetime."),
)
