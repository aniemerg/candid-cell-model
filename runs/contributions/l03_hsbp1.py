"""O75506 PMID 9649501. HSBP1 associates with activated HSF1,
reducing DNA binding and human Hsp70 promoter reporter output.
Use HSPA1A as a representative inducible message. Leave return
to resting monomers to DNAJB1 or DNAJB4 with nuclear HSPA8.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l02_dnajb1 import trimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class HsfRepression(Component):
    source = (
        "One effective HSBP1 binding unit per active trimer. "
        "Assume 1 T capture at unit input and 2 T residence. "
        "Exclude bound trimers from both DNA binding and chaperone "
        "capture until release. Assume rapid promoter equilibrium "
        "at 1 U free trimer, one transcript/T per accessible locus "
        "and fast export. Buffer polymerase and nucleotide supply."
    )
    repressor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    locus: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    output = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * repressor * active,
                    per_cycle=[move(1, active, bound), spend(1, repressor)])
    leave = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, active), form(1, repressor)])
    induce = flow(source=external("implicit_nucleotides"), target=message,
                  rate=output * locus * active / (1 * U + active), publish_total=True)


free = cell.stock(nucleus, "available_hsbp1", U)
held = cell.stock(nucleus, "hsbp1_hsf1_trimer", U)
locus = cell.stock(nucleus, "accessible_hspa1a", U)
message, engaged, inactive, protein = (
    cell.stock(cytosol, name, U) for name in (
        "hspa1a_mrna", "hspa1a_ribosomes", "hspa1a_inactive_message", "inducible_hspa1a",
    )
)
parts: tuple[Component, ...] = (
    HsfRepression(repressor=free, active=trimer, bound=held, locus=locus, message=message),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_hspa1a"),
    tr.MessageDecay(message=message, inactive=inactive).named("hspa1a_message_loss"),
    degradation(protein, 0.05 / T, source="Borrow 20 T HSPA8 lifetime for inducible cytosolic Hsp70."),
)
# Compare DNAJB1 occupancy and ribosome use at equal activated
# HSF1 input. Include three HSF1 per reversibly repressed unit.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, locus, message, engaged, inactive, protein)}
