"""R-HSA-5082409, dissociation of the nuclear HSF1:HSP90 complex. This
cell released HSF1 from the cytosolic aggregate sensor (l09_hsf1) and
assembled trimers from it (l02_dnajb1), with nothing holding the
monomer in between. HSP90 is that holder: it binds the HSF1 monomer and
keeps it from trimerizing, and lets go as unfolded material competes
for the chaperone.

Pools depleted: the HSP90AA1 dimer (l12_fkbp8), shared with FKBP8
loading, the PTGES3 closed state (l06_ptges3), the aggregate sensor
(l09_hsf1), the CDC37 client route and eNOS coupling; and the released
HSF1 monomer (l09_hsf1). Where the released material acts again: the
monomer goes on to the nuclear trimer of l02_dnajb1, and from there to
DNAJB1-HSPA8 disassembly and HSBP1 capture (l03_hsbp1); the dimer
returns to the free HSP90 pool for any of its other clients.

Each held unit is one HSP90AA1 dimer and one HSF1 monomer, counted in
both totals. HSP90 is a repressor here and is not consumed.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_hsf1 import client, released
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChaperoneRepression(Component):
    source = (
        "PMID 9727490 (Zou 1998, Cell; human cells and extracts) "
        "HSP90 represses HSF1 activation, HSF1-HSP90 complexes are "
        "detected before heat shock, and they come apart when the "
        "chaperone is drawn to unfolded protein or inhibited. "
        "Reactome R-HSA-5082409 counts the dissociation in the "
        "nucleus. No affinity or rate is reported. Borrowed: 1/(U T) "
        "capture and 0.5/T basal release from the shared contact "
        "scale of this cell. Assumed: one dimer per monomer, a held "
        "monomer cannot join a trimer, which is how repression is "
        "represented, and aggregate-driven release at the same 0.5/T "
        "with a 1 U half point, so a saturating aggregate load "
        "doubles the escape rate. Those two numbers are the "
        "replaceable part. The aggregate is read, not consumed: it "
        "competes for the chaperone rather than reacting here, and it "
        "stands for unfolded protein load in general. The free dimer "
        "of this cell is kept in the cytosolic ledger, so nuclear "
        "holding assumes rapid nucleocytosolic exchange of HSP90, as "
        "other modules of this cell assume for their nuclear pools. "
        "HSP70, HSP40 and the HSF1 phosphorylation and acetylation "
        "that also restrain HSF1 are left out, not set to zero."
    )
    dimer: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    load: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    sensing = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hold = cycle(rate=capture * dimer * monomer,
                 per_cycle=[spend(1, dimer), spend(1, monomer), form(1, held)])
    detach = cycle(rate=basal * held,
                   per_cycle=[spend(1, held), form(1, dimer), form(1, monomer)])
    sense = cycle(rate=sensing * held * load / (half + load),
                  per_cycle=[spend(1, held), form(1, dimer), form(1, monomer)],
                  publish_extent=True)


# Owned here: the HSF1:HSP90 complex, spent by three steps, so it carries
# its policy here. The HSP90AA1 dimer keeps its owner (l12_fkbp8) and its
# `vacant` share there; the released HSF1 monomer and the aggregate keep
# theirs in l09_hsf1, where the monomer policy is added with this change.
held = cell.stock(cytosol, "hsf1_hsp90", U)
parts: tuple[Component, ...] = (
    ChaperoneRepression(dimer=empty, monomer=released, held=held,
                        load=client).named("l06_hsf1_hsp90_repression"),
    Access(pool=held).named("l06_hsf1_hsp90_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
