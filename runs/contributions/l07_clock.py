"""CLOCK–BMAL1 feedback within the unassigned Pol II completion budget.

CPX-3229 Description supports two target families. PMID 25228643, nuclear
targeting in mouse cells, distinguishes CRY blocking from PER displacement
in the presence of CRY. Borrow those dependencies, collapsing both into a
rapid-equilibrium reduction in promoter activity. No repression by PER
alone. This is a feedback transient without a calibrated circadian period.

The extra CLOCK cohort starts absent. Supply 1 U nuclear CLOCK–BMAL1 to
represent an active phase. Treat its total as stable during 4 T. Both target
families split at most 0.25 U of the existing 1 U other-gene weight,
reserving the remaining 0.75 U for other promoter cohorts.
Unused weight stays with untracked genes. This changes the demand within
that allocation and subsequently competes for shared cytosolic ribosomes.
"""

from cellmodel import Component, Quantity, Stock, T, U, external, flow, function, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions import l07_znf704 as znf
from runs.contributions import l07_dbp_per1 as dbox
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


@function(units_of="productive")
def per_family(productive: Quantity, actb: Quantity, aldh2: Quantity,
               activator: Quantity, cry: Quantity, per: Quantity) -> Quantity:
    # Assume half activation at 1 U. Each 0.01 U is one feedback scale
    # (one percent of total ribosomes), for a low-copy regulatory cohort.
    # Cytosolic protein equivalents proxy a rapidly equilibrating nuclear fraction.
    other = productive * (0.25 * U / (actb + aldh2 + 1 * U))
    inhibition = 100 * cry * ((0.01 * U + per) / (0.01 * U))
    return other * (activator / (activator + 1 * U + inhibition)) / 2


class ClockOutput(Component):
    source = "CPX-3229. Assume rapid processing and export, one message per completion."
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    cry: Stock = reads_amount(U)
    per: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        # Reserve 0.001 of 0.125 U for explicit CRY1 occupancy (l07_cry1).
        rate=0.992 * ac.elongation.turnover * per_family.of(productive, actb, aldh2, activator, cry, per),
        publish_total=True,
    )


class PerOutput(ClockOutput):
    source = "PMIDs 32651256 and 10848603. Assume DBP half activation at 10% of DBP template scale."
    dbp: Stock = reads_amount(U)
    half = parameter(0.0001 * U, within=(0.00000001, 1000))
    vacant: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=ClockOutput.message,
        rate=ac.elongation.turnover * dbox.with_per1.of(
            per_family.of(
                ClockOutput.productive, ClockOutput.actb, ClockOutput.aldh2,
                ClockOutput.activator, ClockOutput.cry, ClockOutput.per,
            ), ClockOutput.productive, ClockOutput.actb, ClockOutput.aldh2, dbp, half, vacant, blocked,
        ),
        publish_total=True,
    )


clock_bmal1 = cell.stock(nucleus, "clock_bmal1", U)
cry = cell.stock(cytosol, "clock_cry", U)
per = cell.stock(cytosol, "clock_per", U)
start: dict[Stock, Quantity] = {clock_bmal1: 0 * U, cry: 0 * U, per: 0 * U}


def family(name: str, protein: Stock) -> tuple[Component, ...]:
    message = cell.stock(cytosol, name + "_mrna", U)
    inactive = cell.stock(cytosol, name + "_inactive_mrna", U)
    engaged = cell.stock(cytosol, name + "_ribosomes", U)
    start.update({message: 0 * U, inactive: 0 * U, engaged: 0 * U})
    output = PerOutput if protein is per else ClockOutput
    sites = {"dbp": dbox.dbp, "vacant": znf.vacant, "blocked": znf.blocked} if protein is per else {}
    return (
        output(
            productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
            activator=clock_bmal1, cry=cry, per=per, message=message, **sites,
        ).named(name + "_output"),
        tr.MessageDecay(message=message, inactive=inactive).named(name + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named(name),
        degradation(protein, 0.25 / T, source="Assume 4 T mean lifetime as for active messages."),
    )


parts: tuple[Component, ...] = (*family("clock_cry", cry), *family("clock_per", per))
