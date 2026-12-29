"""Q9NQA5 RHEA:29671. Conditional renal apical TRPV5 pulse.
Transfer PIP2 opening and the single inhibitory CaM mode from
rabbit TRPV5 (doi:10.1038/s41467-018-06753-6). Model exchangeable
MSRA-repaired CaM only. Ignore background CaM, voltage feedback
and channel renewal during this short inward-driven pulse.

Compare PMCA use at fixed initial PIP2 and varied repaired CaM.
Sum free and inhibited tetramers. Each inhibited channel holds
one CaM and four calcium ions, in addition to free bath and
intracellular calcium. Each entry moves one bath ion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_msra import repaired
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Trpv5(Component):
    source = (
        "Adopt MYLK2 CaM loading and release scales, lumping four-Ca "
        "loading at first encounter. Assume half-opening at half the "
        "reference PIP2 pulse with negligible lipid sequestration. "
        "Use TRPV1 Ca flux scale for fully permissive channels."
    )
    available: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    half = parameter(0.5 * U, within=(0.001, 1000))
    permeability = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    inhibit = cycle(rate=association * available * inside * cam,
                    per_cycle=[move(1, available, blocked), spend(4, inside), spend(1, cam)])
    recover = cycle(rate=release * blocked,
                    per_cycle=[move(1, blocked, available), form(4, inside), form(1, cam)])
    entry = flow(source=outside, target=inside,
                 rate=permeability * available * outside * lipid / (half + lipid), publish_total=True)


surface = cell.stock(cytosol, "apical_trpv5", U)
blocked = cell.stock(cytosol, "apical_trpv5_ca4_cam", U)
route = Trpv5(available=surface, blocked=blocked, lipid=pip2, cam=repaired, outside=bath, inside=calcium)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {surface: 0 * U, blocked: 0 * U}
