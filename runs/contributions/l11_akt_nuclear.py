"""Active AKT1 enters the nucleus and returns, separating two client sets.

At fixed active AKT1 input vary entry and compare cytosolic ZFP36L1,
PRAS40 and 4E-BP1 branches with nuclear SOX2 marking, METTL1
inhibition, B56 beta and PP2A attenuation and TTC3 disposal. The kinase
keeps both phosphates in transit. Count it once across the cytosolic
and nuclear cohorts and their bound states. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_brf1_akt import active, nuclear_active


class AktNuclearShuttle(Component):
    source = (
        "R-HSA-198298 P31749, event reference PMID 12767043. "
        "Andjelkovic et al. 1997 J Biol Chem 272:31515 and Meier et al. "
        "1997 J Biol Chem 272:30491 membrane-activated PKB then appears "
        "in the nucleus within tens of minutes. Earlier modules let "
        "nuclear clients sample the cytosolic cohort directly. Resolve "
        "one nuclear cohort instead. Assume 0.5/T entry and 0.5/T "
        "return, fast against the 10 T active lifetime, so about half "
        "sits on each side without nuclear sinks. Minutes are not "
        "mapped to T. Carrier, Ran and energy use lumped, no cargo "
        "specific receptor assigned. Loss of free kinase stays with "
        "the cytosolic cohort in l04_brf1_akt. Nuclear loss is through "
        "TTC3 and PP2A only. AKT2 and membrane PIP3-bound AKT1 are "
        "not moved."
    )
    cytosolic: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    entry = parameter(0.5 / T, nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=cytosolic, target=nuclear, rate=entry * cytosolic, publish_total=True)
    leave = flow(source=nuclear, target=cytosolic, rate=departure * nuclear, publish_total=True)


parts: tuple[Component, ...] = (
    AktNuclearShuttle(cytosolic=active, nuclear=nuclear_active).named("l11b_akt1_nuclear_shuttle"),
)
start: dict[Stock, Quantity] = {}
