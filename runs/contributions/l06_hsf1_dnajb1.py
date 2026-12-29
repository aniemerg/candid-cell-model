"""R-HSA-4793819, the HSF1 trimer binds a heat shock element on a target
gene. l03_hsbp1 already drives HSPA1A from an accessible locus in
proportion to the free trimer, with HSBP1 holding trimers away from it.
This adds the other classical target of that response, DNAJB1, and with
it the negative feedback the cell was missing: l02_dnajb1 disassembles
HSF1 trimers with DNAJB1 and HSPA8 but supplies that DNAJB1 at a fixed
rate, so the response could not switch itself off.

The free partner that becomes limiting is the nuclear HSF1 trimer. The
competing reactions that see it: the HSPA1A locus of l03_hsbp1, HSBP1
capture there, and the DNAJB1-HSPA8 disassembly of l02_dnajb1 that
returns three monomers. What the change does downstream: the induced
message raises the DNAJB1 supply of l02_dnajb1, and more DNAJB1 takes
trimers apart faster, so a trimer pulse now ends by making the chaperone
that ends it. The cell's own aggregate sensor (l09_hsf1) and the HSP90
holding added in l06_hsf1_hsp90 set how many trimers there are to begin
with.

The element itself is not resolved as a vacant and occupied pair: the
same rapid promoter equilibrium l03_hsbp1 assumes is kept, so the locus
is read and not consumed, and that is what is left simplified here.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, external, flow, parameter, reads_amount, reads_flow
from runs.contributions import l02_dnajb1 as dj, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis


class HseOutput(Component):
    source = (
        "R-HSA-4793819 with PMID 8065924 as its reference, as recalled "
        "and not re-read here: the HSF1 trimer binds heat shock "
        "elements and DNAJB1 is among the genes it induces. No "
        "occupancy or rate is reported. Borrowed unchanged from "
        "l03_hsbp1: one transcript per T per accessible locus with a "
        "1 U half response in free trimer, rapid promoter equilibrium "
        "and buffered polymerase and nucleotides. Assumed: 0.001 U "
        "accessible loci, as for the other elements of this cell, and "
        "that only free trimers act, so HSBP1-held and "
        "chaperone-engaged trimers do not count."
    )
    locus: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    output = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    induce = flow(source=external("implicit_nucleotides"), target=message,
                  rate=output * locus * active / (half + active), publish_total=True)


class HelperInduction(Component):
    source = (
        "No induction ratio for human DNAJB1 is used. Borrowed: the "
        "fractional induction law of l07_chd6 and l06_atf4_nfe2l2, up "
        "to a doubling of the existing supply. Assumed: a 0.01 U "
        "midpoint on the message, and that translation, folding and "
        "nuclear entry stay inside the existing supply, which keeps "
        "its single owner in l02_dnajb1. Both numbers are "
        "replaceable. A measured induction would make the feedback "
        "sharper or weaker; the direction is what matters here."
    )
    supply: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    half = parameter(0.01 * U, within=(0.0001, 1000))
    induce = control(target=supply, replace=supply.baseline * (1 + message / (half + message)))


# Owned here: the DNAJB1 locus and its induced message. The HSF1 trimer
# keeps its owner (l02_dnajb1), which also keeps the DNAJB1 dimer with
# its supply and its shared draw.
locus = cell.stock(nucleus, "accessible_dnajb1", U)
message, inactive = (
    cell.stock(cytosol, "dnajb1_" + key, U) for key in ("induced_mrna", "inactive_mrna")
)
supply, = (p for p in dj.parts
           if isinstance(p, Synthesis) and p.protein.key == dj.helper.key)
parts: tuple[Component, ...] = (
    HseOutput(locus=locus, active=dj.trimer, message=message).named("l06_hsf1_dnajb1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l06_dnajb1_message_loss"),
    HelperInduction(supply=supply.produce, message=message).named("l06_dnajb1_supply_induction"),
    Access(pool=message).named("l06_dnajb1_message_access"),
)
# Offer 0.001 U accessible loci, as for the other elements of this cell.
start: dict[Stock, Quantity] = {locus: 0.001 * U, message: 0 * U, inactive: 0 * U}
