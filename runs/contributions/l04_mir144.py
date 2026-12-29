"""Reactome R-HSA-9657791, PMID 23519696. Hepatic ABCA1
regulation involves two 3'UTR sites. Assume two occupied sites
are needed concurrently for suppression in this optional hepatic
cohort. No claim of measured cooperativity. Count one message per
state and two AGO2, miR-144 and TNRC6C units when fully occupied.
Compare guide pulses for ABCA1 delivery and outer PC, holding total
PC fixed. R-HSA-9618486, PMID 22673513, LXR-responsive
miR-26 repression. Assume a single miR-26 complex also suppresses
delivery. Pool overlapping occupancy into mutually exclusive states.
Use miR-26a as for PTEN and compare CDC6 availability at fixed
loaded input. Borrow PTEN binding and release (1 T at unit inputs). R-HSA-9624925, PMC2951399, human HuS-E/2 cells.
Collapse three putative sites to one effective inhibitory miR-33a
occupancy. Assume miR-132 kinetics (1 T capture at unit inputs,
1 T residence and 0.25/T guide loss). Compare matched miR-33a
and miR-26a inputs for shared AGO2 depletion and PC movement.
Keep the existing implicit synthesis and degradation.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow, spend
from runs.contributions import l06_mir132 as risc, l09_abca1 as transporter
from runs.contributions import l06_vapa as family
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Synthesis


class SecondSite(Component):
    source = (
        "Assume independent equivalent sites at miR-132 rates. Two "
        "first encounters and two ways to lose one of two guides. "
        "Assume 0.1 U equivalent unresponsive background message, "
        "with the modeled fraction drawn from basal surface delivery."
    )
    loaded: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    bound26: Stock = reads_amount(U)
    bound33: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    background = 0.1 * U
    bind = cycle(rate=capture * loaded * effector * single,
                 per_cycle=[move(1, single, double), spend(1, loaded), spend(1, effector)])
    release = cycle(rate=off * double,
                    per_cycle=[move(1, double, single), form(1, loaded), form(1, effector)])
    suppress = control(target=supply, replace=supply.baseline * (
        (background + free + single) / (background + free + single + double + bound26 + bound33)
    ))


guide, loaded, message, single, double = (
    cell.stock(cytosol, key, U) for key in
    ("mir144", "ago2_mir144", "abca1_message", "abca1_one_mir144", "abca1_two_mir144")
)
bound26 = cell.stock(cytosol, "abca1_mir26a", U)
guide33, loaded33, bound33 = (
    cell.stock(cytosol, key, U) for key in ("mir33a", "ago2_mir33a", "abca1_mir33a")
)
delivery = next(p for p in transporter.parts if isinstance(p, Synthesis))
parts: tuple[Component, ...] = (
    risc.Mecp2Target(guide=guide, ago2=risc.ago.ago2, loaded=loaded, effector=risc.effector,
                     message=message, bound=single, capture=2 / (U * U * T)).named("abca1_first_site"),
    Access(pool=loaded).named("mir144_access"),
    Access(pool=single).named("abca1_single_access"),
    Access(pool=message).named("abca1_message_access"),
    family.FamilyCapture(loaded=family.loaded26, effector=family.scaffold,
                         template=message, bound=bound26).named("abca1_mir26a_capture"),
    Access(pool=loaded33).named("mir33a_loaded_access"),
    risc.Mecp2Target(guide=guide33, ago2=risc.ago.ago2, loaded=loaded33, effector=risc.effector,
                     message=message, bound=bound33).named("abca1_mir33a_capture"),
    SecondSite(bound33=bound33, bound26=bound26, loaded=loaded, effector=risc.effector, free=message, single=single,
               double=double, supply=delivery.produce),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (guide, loaded, message, single, double, bound26, guide33, loaded33, bound33)}


