"""Human mitochondrial P5CS competes with EARS2 for ATP and glutamate.

R03 P54886 row 309776 (IDA), RHEA:14877 forward plus RHEA:19541 in
reverse. UniProt P54886-1 supports a bifunctional catalyst. Count a
completed pair of reactions, omitting transient glutamyl phosphate and
assuming tight coupling. The semialdehyde pool includes cyclized P5C
equivalents without fixing their ratio. Buffer protons.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l05_aldh4a1 import p5c as semialdehyde
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate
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
    amino: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * active * amino * atp * reduced,
        per_cycle=[spend(1, amino), spend(1, atp), spend(1, reduced),
                   form(1, product), form(1, adp), form(1, pi), form(1, oxidized)],
        publish_extent=True,
    )


class PamEntry(Component):
    source = (
        "Reactome R-HSA-1299480, PMID 23811401 (human TIM23 presequence "
        "recognition). Assume ALDH18A1 follows this general matrix route. "
        "Index the IMS face and inner membrane under matrix as in l03_timm9. "
        "One precursor per preassembled TIMM23-PAM slot. Assume 1 T for "
        "capture at unit capacity, 1 T for pooled translocation, processing "
        "and assembly at reference 3 U ATP. One ATP per tracked motor "
        "cycle is a lower bound. Assume permissive membrane potential."
    )
    precursor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.333333 / (U * T), nonnegative=True)
    capture = cycle(rate=association * precursor * free,
                    per_cycle=[spend(1, precursor), spend(1, free), form(1, held)])
    deliver = cycle(rate=transfer * held * atp,
                    per_cycle=[spend(1, held), spend(1, atp), form(1, free),
                               form(1, imported), form(1, adp), form(1, pi)],
                    publish_extent=True)


slots = cell.stock(matrix, "free_timm23_pam", U)
precursor = cell.stock(matrix, "ims_aldh18a1_precursor", U)
held = cell.stock(matrix, "timm23_pam_aldh18a1", U)
active = cell.stock(matrix, "active_aldh18a1", U)
nadph = cell.stock(matrix, "nadph", U)
nadp = cell.stock(matrix, "nadp", U)
p5cs = P5CSSynthesis(active=active, amino=glutamate, product=semialdehyde,
                     atp=atp_m, adp=adp_m, pi=phosphate, reduced=nadph, oxidized=nadp)
uptake = PamEntry(precursor=precursor, free=slots, held=held, imported=active,
                  atp=atp_m, adp=adp_m, pi=phosphate).named("p5cs_pam")
supply = synthesis(precursor, 0.05 * U / T, source="Prior P5CS supply now covers translation and TOM only.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime, slow versus charging.")
parts: tuple[Component, ...] = (p5cs, supply, loss, uptake)
# One reducing equivalent per 1 U glutamate pulse. Compare EARS2 direct
# charging at fixed input with and without P5CS catalytic activity.
start: dict[Stock, Quantity] = {
    # At reduced slots expect less replacement. Free plus held stays fixed.
    slots: 1 * U, precursor: 0 * U, held: 0 * U,
    active: 1 * U, nadph: 1 * U, nadp: 0 * U,
}
