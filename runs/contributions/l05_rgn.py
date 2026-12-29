"""Q15493 RHEA:10440, PMID 20329768 human SMP30 gluconolactone
kinetics. Zinc Km 2.7 mM, kcat 341/s. Manganese Km 0.6 mM,
kcat 79/s. At 100 micromolar/U as for IDNK, half responses
are 27 and 6 U. Preserve only the turnover ratio with assumed
1/T zinc maximum like IDNK. Do not use metal Kd as substrate Km.
Partition one active cohort by a fixed fraction, selecting Mn
by default. Metals retained. Other forms omitted.

Use a short free D-glucono-1,5-lactone pulse distinct from
phosphorylated G6PD product. Count one C6 acid per opening.
Water and protons buffered. Ignore nonenzymatic opening in this
limited comparison. Trace ATP demand and subsequent PGD reduction
of NADP as the metal fraction varies at equal enzyme amount."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow
from runs.contributions.l10_idnk import acid


class Regucalcin(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    zinc = parameter(0, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    _response = (zinc * substrate / (27 * U + substrate)
                 + (1 - zinc) * (79 / 341) * substrate / (6 * U + substrate))
    hydrolyze = flow(source=substrate, target=acid, rate=turnover * active * _response,
                     publish_total=True)


active = cell.stock(cytosol, "active_metal_rgn", U)
substrate = cell.stock(cytosol, "d_glucono_1_5_lactone", U)
reaction = Regucalcin(
    active=active,
    substrate=substrate,
    acid=acid,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (undefined,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    substrate: 0 * U,
}
