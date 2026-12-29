"""Cytosolic AMPD2 in a hepatic pulse, Q01433 RHEA:14777.

PMC13883571, full-length human AMPD2-2. At 2 mM ATP use AMP Km 350
micromolar and GTP competitive Ki 74 micromolar. Use apparent Pi
Ki 10 mM and approximate free regulators from the same 1 mM/U scale.
Cooperative MgATP activation modeled with assumed 1 U midpoint and
Hill exponent two. Approximate joint inhibition with independent
factors, omitting additional Pi enhancement of GTP inhibition.
Use effective active enzyme rather than converting 12.7/s to 1/T.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_impdh1 import imp
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticAmpDrain(Component):
    source = (
        "Borrow AMPD1 maximum 1/T. ATP, GTP and Pi regulate without "
        "consumption. Each AMP leaves one IMP for IMPDH1 and releases "
        "one ammonium. Water, Mg and proton activity buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = enzyme * atp * atp / (1 * U * U + atp * atp)
    _half = 0.35 * U * (1 + gtp / (0.074 * U)) * (1 + pi / (10 * U))
    deaminate = cycle(
        rate=turnover * _available * substrate / (_half + substrate),
        per_cycle=[move(1, substrate, product), form(1, nitrogen)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ampd2_full_length", U)
parts: tuple[Component, ...] = (
    HepaticAmpDrain(enzyme=active, substrate=amp, product=imp, nitrogen=ammonium,
                    atp=atp_c, gtp=gtp, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional hepatic AMPD2 cohort."),
    degradation(active, 0.05 / T, source="Borrow AMPD3 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
