"""UPB-Q14203-Q9Y496. KIF3A brings dynactin to subdistal appendages.

PMID 23386061 (Kodani et al. 2013, EMBO J 32:597-607; Kif3a-null and
knockdown mammalian cells, binding assays): Kif3a sits on the mother
centriole and binds the dynactin subunit p150Glued. Without Kif3a the
subdistal appendages lack p150Glued and ninein, microtubule anchoring
fails and centriole pairing weakens. Depleting p150Glued alone gives
the same result. Motor-dead Kif3a still restores p150Glued, and cells
lacking Ift88 do not show the defect, so this role is separate from
transport. The queue record PMIDs concern other p150Glued functions.
No binding constant or residence was measured.

One assembled KIF3 complex (l08_kif3 motor, the KIF3A-containing pool
with an existing turnover owner) and one free dynactin (l11_dynactin)
dock together on a ninein-positive appendage set that already holds a
microtubule end (l12_ccdc120 anchored). While docked the end cannot
be released, so anchored polymer lasts longer. Dynactin held there is
unavailable to dynein and BICD2 for retrograde transport, and the
KIF3 complex is unavailable for late endosome positioning and FLCN
transport. Docking is one step that needs all three, so the two
soluble pools are untouched until appendage sets are supplied and no
cytosolic KIF3-dynactin pair forms away from the centriole.

Assumed: this is a reinforcement of existing anchoring. The paper
reports that anchoring and ninein localization need Kif3a, which is
stronger than what is coded, because l12_ccdc120 assembles ninein
sets without it and that is left unchanged. Docking only on sets with
an end, one KIF3 and one dynactin per set, a 1/(U U T) encounter at
unit partners and the 4 T appendage residence of l12_ccdc120. ATP is
not used. Count the docked state once toward KIF3, once toward
dynactin and toward every anchored-set balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_kif3 import motor
from runs.contributions.l11_dynactin import dynactin
from runs.contributions.l12_ccdc120 import anchored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AppendageDynactin(Component):
    source = (
        "PMID 23386061. Both rates assumed: 1/(U U T) docking at unit "
        "KIF3, dynactin and anchored set, and 0.25/T undocking. No "
        "motor stepping and no nucleotide."
    )
    kinesin: Stock = reads_amount(U)
    dynactin: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    reinforced: Stock = reads_amount(U)
    docking = parameter(1 / (U * U * T), nonnegative=True)
    undocking = parameter(0.25 / T, nonnegative=True)
    dock = cycle(rate=docking * kinesin * dynactin * anchored,
                 per_cycle=[spend(1, kinesin), spend(1, dynactin), move(1, anchored, reinforced)],
                 publish_extent=True)
    undock = cycle(rate=undocking * reinforced,
                   per_cycle=[move(1, reinforced, anchored), form(1, kinesin), form(1, dynactin)])


reinforced = cell.stock(cytosol, "ccdc120_cep170_nin_end_dynactin_kif3", U)
parts: tuple[Component, ...] = (
    AppendageDynactin(kinesin=motor, dynactin=dynactin, anchored=anchored,
                      reinforced=reinforced).named("l01b_dctn1_kif3a_appendage"),
)
# Compare anchored polymer, active dynein-dynactin-BICD2 and peripheral
# late endosomes across KIF3 supply at fixed appendage sets.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {reinforced: 0 * U}
