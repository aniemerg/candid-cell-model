"""Human mitochondrial P5CS competes with EARS2 for ATP and glutamate.

R03 P54886 row 309776 (IDA), RHEA:14877 forward plus RHEA:19541 in
reverse. UniProt P54886-1 supports a bifunctional catalyst. Human-GEM MAR03895 separates glutamate phosphorylation.
Borrow the channeling hypothesis from Drosophila P5CS structures
(doi:10.7554/eLife.76107). Count one retained glutamyl-5-phosphate
per occupied site and exclude this state from LONP1 capture.
The semialdehyde pool includes cyclized P5C
equivalents without fixing their ratio. Buffer protons.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l05_aldh4a1 import p5c as semialdehyde
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis



class P5CSSynthesis(Component):
    source = (
        "R03 GO:0004349 and GO:0004350. In the low-substrate approximation "
        "match direct EARS2 demand at unit catalyst, carrier and NADPH. "
        "This is an illustrative competition scale, omitting feedback."
    )
    active: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    # Assume the reductase clears occupied sites tenfold faster than
    # kinase loading at unit inputs. Omit intermediate leakage.
    reduction = parameter(1 / (U * T), nonnegative=True)
    load = cycle(
        rate=activity * active * amino * atp,
        per_cycle=[spend(1, active), spend(1, amino), spend(1, atp),
                   form(1, loaded), form(1, adp)],
        publish_extent=True,
    )
    convert = cycle(
        rate=reduction * loaded * reduced,
        per_cycle=[spend(1, loaded), spend(1, reduced), form(1, active),
                   form(1, product), form(1, pi), form(1, oxidized)],
        publish_extent=True,
    )


class PamEntry(Component):
    source = (
        "Reactome R-HSA-1299480, PMID 23811401 (human TIM23 presequence "
        "recognition). Assume ALDH18A1 follows this general matrix route. "
        "Index the IMS face and inner membrane under matrix as in l03_timm9. "
        "One precursor per preassembled TIMM23-PAM slot. Assume 1 T for "
        "capture at unit capacity and permissive membrane potential."
    )
    precursor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=association * precursor * free,
                    per_cycle=[spend(1, precursor), spend(1, free), form(1, held)])


class MotorAccess(Component):
    source = "Shared HSPA9 availability across matrix clients and free motor loss."
    motor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(motor, capacity=ceiling * motor, grant=proportional)


class MatrixMotor(Component):
    source = (
        "R-HSA-1299475 and PMID 18678864 support an ATP-dependent "
        "mtHSP70 import motor by yeast analogy. Assume one representative "
        "HSPA9 ATP cycle per cargo as a lower bound. Release pore at "
        "translocation. Count ADP in motor until exchange, folding and "
        "processing are complete. Assign one T each at unit motor and "
        "3 U ATP. Free motor alone is subject to turnover."
    )
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (3 * U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    pull = cycle(
        rate=transfer * held * atp * motor,
        per_cycle=[spend(1, held), spend(1, atp), spend(1, motor),
                   form(1, free), form(1, complexed), form(1, pi)],
        publish_extent=True,
    )
    finish = cycle(
        rate=release * complexed,
        per_cycle=[spend(1, complexed), form(1, imported), form(1, motor), form(1, adp)],
        publish_extent=True,
    )


motor = cell.stock(matrix, "free_hspa9", U)
bound = cell.stock(matrix, "hspa9_adp_aldh18a1", U)
slots = cell.stock(matrix, "free_timm23_pam", U)
precursor = cell.stock(matrix, "ims_aldh18a1_precursor", U)
held = cell.stock(matrix, "timm23_pam_aldh18a1", U)
active = cell.stock(matrix, "active_aldh18a1", U)
nadph = cell.stock(matrix, "nadph", U)
nadp = cell.stock(matrix, "nadp", U)
loaded = cell.stock(matrix, "aldh18a1_glutamyl_5_phosphate", U)
p5cs = P5CSSynthesis(active=active, loaded=loaded, amino=glutamate, product=semialdehyde,
                     atp=atp_m, adp=adp_m, pi=phosphate, reduced=nadph, oxidized=nadp)
uptake = PamEntry(precursor=precursor, free=slots, held=held).named("p5cs_pam")
# Test slow spontaneous ADP release for this cargo alone.
# l03_grpel1 adds explicit exchange. Other cargos retain lumped release.
translocation = MatrixMotor(held=held, free=slots, motor=motor, complexed=bound, release=0.1 / T,
                             imported=active, atp=atp_m, adp=adp_m, pi=phosphate)
# Measured: non-dividing primary human hepatocyte ALDH18A1 half-lives 42.99
# and 42.129 h (Mathieson et al., PMID 29449567, row 179, gene-level). Mean
# on a 10 min per T clock, one of the shortest in the matrix set. Before
# this the imported enzyme had no first-order loss at all and the 0.05 U/T
# precursor supply let it grow without bound; the supply now balances 1 U
# of free enzyme at the measured rate. The measurement pools every route,
# including the LONP1 capture of l03_lonp1, which still retires enzyme on
# top of this when the protease is supplied, so the two together overstate
# loss in that case.
retirement = 0.693147 / (42.5595 * 6 * T)
supply = synthesis(precursor, retirement * (1 * U), source="Replacement balancing the measured loss. Covers translation and TOM only.")
parts: tuple[Component, ...] = (
    Access(pool=active).named("free_p5cs_access"),
    p5cs, supply, uptake, translocation, MotorAccess(motor=motor),
    degradation(active, retirement, source="Measured hepatocyte half-life, PMID 29449567 row 179."),
    synthesis(motor, 0.05 * U / T, source="Assume import balances free motor at unit amount."),
    degradation(motor, 0.05 / T, source="Assume motor lifetime of 20 T."),
)
# One reducing equivalent per 1 U glutamate pulse. Compare EARS2 direct
# charging at fixed input with and without P5CS catalytic activity.
start: dict[Stock, Quantity] = {
    # At reduced slots expect less replacement. Free plus held stays fixed.
    # Include bound once each for motor, P5CS and adenylate balances.
    motor: 1 * U, bound: 0 * U,
    slots: 1 * U, precursor: 0 * U, held: 0 * U,
    # In low NADPH, ATP can still enter ADP. The load minus convert
    # extent retains one phosphate, glutamate backbone and enzyme each.
    loaded: 0 * U, active: 1 * U, nadph: 1 * U, nadp: 0 * U,
}
