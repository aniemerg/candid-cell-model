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
R-HSA-9618479. Replace implicit synthesis with explicit starts
on free and singly miR-144-bound messages. Preserve the original
surface loss. Assume 0.05 U initial message for the original
0.05 U/T supply at unit ribosome and channel, before transit delays.
One 80S and SEC61 per chain, then one COPII slot until uncoating.
Compare PC redistribution and receptor traffic with limited coat.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow, spend
from runs.contributions import l06_mir132 as risc, l09_abca1 as transporter
from runs.contributions import l06_vapa as family, l06_secretory as entry, l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Synthesis


class SecondSite(Component):
    source = (
        "Assume independent equivalent sites at miR-132 rates. Two "
        "first encounters and two ways to lose one of two guides. "
    )
    loaded: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    bind = cycle(rate=capture * loaded * effector * single,
                 per_cycle=[move(1, single, double), spend(1, loaded), spend(1, effector)])
    release = cycle(rate=off * double,
                    per_cycle=[move(1, double, single), form(1, loaded), form(1, effector)])
    replace_supply = control(target=supply, replace=0 * supply.baseline)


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
    SecondSite(loaded=loaded, effector=risc.effector, single=single,
               double=double, supply=delivery.produce),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (guide, loaded, message, single, double, bound26, guide33, loaded33, bound33)}
start[message] = 0.05 * U


class AbcaInsertion(entry.LuminalTransit):
    source = (
        "R-HSA-9618479. Use ER membrane cargo, pooling targeting with "
        "initiation as for TGFBR3. Assume 1 T unit capture and transit."
    )


busy, busy_single, er, coated, outbound = (
    cell.stock(cytosol, "abca1_" + key, U) for key in ("sec61_80s", "single_80s", "er", "copii", "outbound")
)
parts += (
    AbcaInsertion(template=message, channel=entry.site, ribosome=entry.free,
                  complex_=busy, lumen=er).named("abca1_free_start"),
    AbcaInsertion(template=single, channel=entry.site, ribosome=entry.free,
                  complex_=busy_single, lumen=er).named("abca1_single_start"),
    # Assume rapid Golgi to surface transfer after COPII transit.
    coat.Budding(cargo=er, capacity=coat.free, loaded=coated, outbound=outbound,
                 arrived=transporter.active).named("abca1_surface_delivery"),
)
start.update({s: 0 * U for s in (busy, busy_single, er, coated, outbound)})
