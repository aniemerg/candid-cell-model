"""Continue EMG1 methylation (R-HSA-6790906) into late 40S maturation.

PMID 27084949, human and yeast 18S modification and processing data,
supports cytosolic TSR3 transfer of aminocarboxypropyl to position
1248 in human 18S. Follow only the N1-methylated cohort. No assertion
that prior methylation is obligatory for all TSR3 substrates. Retain
the separately supplied EMG1 donor pulse. Use rapid nucleocytosolic
exchange for SAM and MTA in the second reaction as in l11_putrescine.

Split existing marked export equally into unresolved and explicitly
processed cohorts without increasing total export. Unresolved particles
keep the lumped transit rule. For the resolved cohort use nuclear PARN trimming, export, TSR3
transfer and the existing RIOK1 and NOB1 maturation route. Supply
NOB1-PNO1 and RPS26 for that route. The order relative to EMG1
is illustrative. Nuclear PARN has its own compartmental supply. At fixed
positive EMG1 input compare 0.1 vs 1 U TSR3. Each transfer consumes
one more SAM and creates one MTA. Include waiting particles in the
small subunit balance before l05_processome.mature sees the product.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, move, parameter, proportional, reads_amount, reads_flow, share, spend
from runs import expression_sources
from runs.contributions import l05_emg1 as writer, l05_processome as ssu
from runs.contributions.l04_dtwd2 import mta
from runs.contributions.l07_kmt2a import sam
from runs.expression_inventory import cytosol
from runs.contributions import l05_riok1 as terminal
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Late40S(Component):
    source = (
        "PMID 27084949. Borrow EMG1 transit and 4/T allocation ceiling. "
        "Assume 1 T maturation at unit TSR3 and 4 U SAM like DTWD2."
    )
    marked: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ordinary: Flow = reads_flow(U / T)
    resolved = parameter(0.5, within=(0, 1))
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(marked, capacity=ceiling * marked, grant=proportional)
    bypass = control(target=ordinary, replace=ordinary.baseline * (1 - resolved))
    # R-HSA-6791223. Human 18S-E studies PMIDs 23482395 and 28402503
    # place PARN before cytosolic NOB1. Count one ITS1 interval here,
    # separate from the terminal trailer. Match original exit at unit
    # PARN. One NOB1-PNO1 set accompanies each exported subunit.
    trim = cycle(rate=resolved * writer.emg1.transit * marked * nuclease / (1 * U),
                 per_cycle=[move(1, marked, trimmed), form(1, removed)])
    export = cycle(rate=terminal.route.export * trimmed * sets,
                   per_cycle=[move(1, trimmed, waiting), spend(1, sets)])
    transfer = cycle(
        rate=activity * waiting * enzyme * donor,
        per_cycle=[move(1, waiting, mature), spend(1, donor), form(1, spent)],
        publish_extent=True,
    )


parn = cell.stock(nucleus, "active_nucleolar_parn", U)
trimmed = cell.stock(nucleus, "trimmed_18se_m1psi1248", U)
removed = cell.stock(nucleus, "parn_its1_excised", U)
waiting = cell.stock(cytosol, "pre40s_m1psi1248", U)
active = cell.stock(cytosol, "active_tsr3", U)
route = Late40S(marked=writer.modified, waiting=waiting, mature=terminal.late,
                nuclease=parn, trimmed=trimmed, removed=removed, sets=terminal.sets,
                enzyme=active, donor=sam, spent=mta, ordinary=writer.emg1.finish)
parts: tuple[Component, ...] = (
    route,
    synthesis(parn, 0.1 * U / T, source="Assume unit nucleolar PARN steady state."),
    degradation(parn, 0.1 / T, source="Borrow cytosolic PARN lifetime of 10 T."),
    synthesis(active, 0.1 * U / T, source="Effective supply maintaining 1 U TSR3."),
    degradation(active, 0.1 / T, source="Borrow EMG1 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {parn: 1 * U, trimmed: 0 * U, removed: 0 * U, waiting: 0 * U, active: 1 * U}


# TSR3 (UniProt Q9UJK0, RHEA:63296) supplies the cytosol pool read by Late40S.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TSR3", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
