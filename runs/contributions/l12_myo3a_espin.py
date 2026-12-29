"""PMID 19287378. Resolve espin 1 transport and WH2-dependent
growth in the sensory protrusion cohort. Compare MYO3B delivery
and ACTB monomer demand across MYO3A phosphorylation states.
Count one espin per loaded or tip complex and retain the incoming
motor mark. Only free motors undergo l11_myo3a turnover or marking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_myo3a import unmarked, marked, feedback
from runs.contributions.l12_myo3b import espin, filament, actb_protein, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EspinRun(Component):
    source = (
        "Transfer l11_myo3a construct ATPase ratios (PMC2975201) "
        "to cargo transit as a hypothesis. Partition loaded motors "
        "out of basal hydrolysis. Borrow MYO3B one effective ATP "
        "per run, 2 T residence and 0.6/(U T) tip growth scale."
    )
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    speed = parameter(1, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    growth = parameter(0.6 / (U * T), nonnegative=True)
    load = cycle(rate=capture * motor * cargo, per_cycle=[move(1, motor, loaded), spend(1, cargo)])
    deliver = cycle(rate=feedback.motor * speed * loaded * atp * track / (track + half),
                    per_cycle=[move(1, loaded, tip), move(1, atp, adp), form(1, pi)], publish_extent=True)
    release = cycle(rate=off * tip, per_cycle=[move(1, tip, motor), form(1, cargo)])
    extend = flow(source=monomer, target=track, rate=growth * tip * monomer, publish_total=True)


parts: tuple[Component, ...] = (
    Access(pool=espin).named("free_espin_access"),
    Access(pool=marked).named("myo3a_marked_access"),
)
start: dict[Stock, Quantity] = {}
for label, motor, speed, half in (
    ("myo3a", unmarked, 1, 1), ("phospho_myo3a", marked, 0.51 / 0.77, 19 / 9),
):
    loaded = cell.stock(cytosol, label + "_espin1_loaded", U)
    tip = cell.stock(cytosol, label + "_espin1_tip", U)
    parts += (EspinRun(motor=motor, cargo=espin, loaded=loaded, tip=tip, track=filament,
                       monomer=actb_protein, atp=atp_c, adp=adp_c, pi=phosphate_c,
                       speed=speed, half=half * U).named(label + "_espin_run"),)
    start.update({loaded: 0 * U, tip: 0 * U})
