"""Q9H0B6, PMID 22172677. ARL8-GTP and PLEKHM2 recruit
kinesin-1 to lysosomes. Select l01_rufy3's central cargo as an
ARL8B cohort and shared mobile kinesin as heavy-chain dimers with
light chains resolved separately for this route. Omit KLC1 cargo.
At matched cargo compare RUFY3 reuse and KLC2 marking as PLEKHM2
varies. Count one cargo, its bound nucleotide and one PLEKHM2 in
docked and moving, plus two KLC2 and one motor dimer in moving.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_klc2 import chain
from runs.contributions.l01_rufy3 import arrived, cargo, atp_c, adp_c, phosphate_c
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Arl8Capture(BAF45Binding):
    source = "Assume one adaptor per available organelle, 1/(U T) capture and 2 T residence."


class OutwardTransit(Component):
    source = (
        "Assume loading from the accessible unmarked KLC2 cohort, "
        "with marked chains unavailable during this short comparison. "
        "Lump two light-chain encounters with motor docking over 1 T "
        "at unit inputs. Borrow KIF5C 1 U track midpoint and one ATP "
        "per trip. Rapid partner exchange at arrival."
    )
    docked: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * docked * light * light * motor,
                 per_cycle=[move(1, docked, moving), spend(2, light), spend(1, motor)])
    deliver = cycle(rate=travel * moving * atp * track / (track + 1 * U),
                    per_cycle=[move(1, moving, peripheral), form(1, adaptor), form(1, motor),
                               form(2, light), move(1, atp, adp), form(1, pi)], publish_extent=True)


adaptor, docked, moving = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_plekhm2", "central_arl8_plekhm2", "arl8_plekhm2_klc2_kinesin")
)
parts: tuple[Component, ...] = (
    Arl8Capture(scaffold=arrived, partner=adaptor, assembled=docked),
    OutwardTransit(docked=docked, light=chain, motor=mobile, moving=moving, track=polymer,
                   peripheral=cargo, adaptor=adaptor, atp=atp_c, adp=adp_c, pi=phosphate_c),
    *(Access(pool=s).named(f"plekhm2_access_{i}") for i, s in enumerate((chain, adaptor, docked))),
    synthesis(adaptor, 0 * U / T, source="Optional PLEKHM2 supply."),
    degradation(adaptor, 0.05 / T, source="Match unbound RUFY3 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# PLEKHM2 (UniProt Q8IWE5) supplies the cytosol pool read by Arl8Capture.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PLEKHM2", adaptor, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
