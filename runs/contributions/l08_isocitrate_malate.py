"""Human-GEM 2.2.0 MAR02216, P53007. SLC25A1 substrate roster
and PMC9792894 support tricarboxylate exchange. Extend the citrate
mechanism to D-threo-isocitrate. Buffer the accompanying proton at
matched pH and collapse outer-membrane passage. Assume dilute loads,
so shared carrier amount scales both fluxes without saturation.

Vary cytosolic malate at equal matrix isocitrate. Compare NADH from
IDH3 with NADPH from IDH1 and IDH2. Each outward exchange moves six
carbons to cytosol and four into matrix. Track each acid separately
on both sides, correcting for aconitases and dehydrogenases.

Niu PMID 35579278 EV2 Tab3 row 4644 estimates 4.2 million hepatic
copies per cell. Mathieson PMID 29449567 Data 2 row 4395 reports
145.532 and 139.967 h. No ploidy, active-fraction or h/T conversion.
Keep the sole supply and loss in l03_slc25a1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_slc25a1 import active, malate_c, malate_m
from runs.contributions.l10_idh1 import isocitrate as cytosolic
from runs.contributions.l10_idh3 import isocitrate as matrix_iso


class IsocitrateMalate(Component):
    source = (
        "Match SLC25A1 citrate/malate 0.5/T fractional passage at "
        "unit carrier and counter-substrate with equal reference volumes. "
        "Relative affinity unknown. Existing aconitase and malate "
        "allocations cover both new demands."
    )
    carrier: Stock = reads_amount(U)
    im: Stock = reads_amount(U)
    ic: Stock = reads_amount(U)
    mm: Stock = reads_amount(U)
    mc: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    export = cycle(rate=activity * carrier * im * mc,
                   per_cycle=[move(1, im, ic), move(1, mc, mm)], publish_extent=True)
    uptake = cycle(rate=activity * carrier * ic * mm,
                   per_cycle=[move(1, ic, im), move(1, mm, mc)], publish_extent=True)


route = IsocitrateMalate(carrier=active, im=matrix_iso, ic=cytosolic, mm=malate_m, mc=malate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
