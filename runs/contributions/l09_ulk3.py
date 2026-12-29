"""Conditional redistribution of a mobile VPS4 cohort during cytokinesis.

Q6PHR2, RHEA:17989. PMID 26011858 Fig 6F reports stronger VPS4 binding
with phosphomimetic IST1. Hypothesize that endosome-available VPS4A
can exchange with a midbody cohort in this context. Count one functional
VPS4 unit per IST1 and compare l11_vps4a ESCRT-III recycling. Neither
a measured VPS4A preference nor a cell division time is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_vps4a import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ist1Phosphorylation(Component):
    source = (
        "Pool the four serines from the human cell study, four ATP "
        "transfers with one limiting encounter. Assume unit transfer "
        "per T at unit kinase and ATP, ignoring intermediate states. "
        "Only unbound IST1 is available to ULK3 over this pulse."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, marked), move(4, atp, adp)], publish_extent=True)


class Ist1Capture(Component):
    source = (
        "Borrow endosomal encounter scale. Assume phosphorylation doubles "
        "capture at equal free IST1 with unchanged one-T residence."
    )
    motor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * motor * client,
                 per_cycle=[move(1, client, complexed), spend(1, motor)])
    detach = cycle(rate=release * complexed,
                   per_cycle=[move(1, complexed, client), form(1, motor)])


class PhosphoIst1Capture(Ist1Capture):
    source = "Assume a doubled encounter rate as a sensitivity case for PMID 26011858."
    bind = cycle(rate=2 * Ist1Capture.encounter * Ist1Capture.motor * Ist1Capture.client,
                 per_cycle=[move(1, Ist1Capture.client, Ist1Capture.complexed), spend(1, Ist1Capture.motor)])


active = cell.stock(cytosol, "active_ulk3", U)
plain = cell.stock(cytosol, "midbody_ist1", U)
marked = cell.stock(cytosol, "midbody_phospho_ist1", U)
bound = cell.stock(cytosol, "ist1_vps4a", U)
held = cell.stock(cytosol, "phospho_ist1_vps4a", U)
route = Ist1Phosphorylation(kinase=active, substrate=plain, marked=marked, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route, Access(pool=plain).named("ist1_access"), Access(pool=enzyme).named("vps4a_access"),
    Ist1Capture(motor=enzyme, client=plain, complexed=bound).named("ist1_capture"),
    PhosphoIst1Capture(motor=enzyme, client=marked, complexed=held).named("phospho_ist1_capture"),
    synthesis(active, 0 * U / T, source="Conditional active ULK3 pulse."),
    degradation(active, 0.1 / T, source="Borrow VPS4A lifetime."),
)
# Supply IST1 and ULK3. Both complexes withhold VPS4A and IST1.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, plain, marked, bound, held)}
