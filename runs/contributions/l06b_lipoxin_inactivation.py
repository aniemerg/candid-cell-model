"""The lipoxin inactivation route, on the enzymes the prostaglandin one uses.

R-HSA-2161844, "15k-LXA4 is reduced to dhk-LXA4 by PTGR1", in Biosynthesis
of Lipoxins, with its named predecessor the 15-dehydrogenation that makes
the ketone. Both enzymes are already in this cell and both are busy with
the other substrate. l03_hpgd runs 15-PGDH on PGE2 to 15-keto-PGE2 with
NAD+, and l01_ptgr1 extends that pulse, reducing the ketone to
13,14-dihydro-15-keto-PGE2 with NADPH. Neither knows there is a second
eicosanoid that goes down the same two steps with the same two enzymes.

The question in two parts. What limits this step: the ketone above it, and
with it both enzyme cohorts and both reduced cofactors, every one of them
shared. The lipoxin and the prostaglandin now contend for one 15-PGDH
cohort and one NAD+ pool at the first step and one PTGR1 cohort and one
NADPH pool at the second, so a lipoxin pulse slows the prostaglandin route
and the reverse, which is the coupling this module creates and the thing to
measure. How it affects the next use of the product: it ends it. The
13,14-dihydro-15-keto lipoxin is the inactive terminus of the series, and
what the step really does is take the mediator out of circulation, so the
honest statement of the downstream is that nothing consumes the product and
the measurable consequence runs the other way, through the enzymes and
cofactors the step borrows.

Evidence
- The event's references, PMID 8576264 and PMID 10837478, on the metabolic
  inactivation of lipoxin A4 and the oxidoreductases that carry it. The
  content used is the two-step route the reaction names: C15 alcohol to
  ketone, then 13,14 reduction, the second step carried by the same
  15-oxoprostaglandin 13-reductase that reduces 15-keto-PGE2. No rate is
  taken from either.
- l03_hpgd owns the 15-PGDH cohort, its P15428 annotation, the Km values
  from the placental enzyme (PMID 170102) and the 100 micromolar per U
  scale they are read on. l01_ptgr1 owns the PTGR1 cohort, its Q14914
  annotation and the PMID 25619643 kinetics that identify 15-keto-PGE2
  among its efficient NADPH-dependent substrates. Both components are
  reused unchanged here, so each equation has one definition and both
  enzymes keep their single supply and loss where they are.

Measured, borrowed, assumed
- Measured: that lipoxin A4 is inactivated by 15-dehydrogenation followed
  by 13,14-reduction, and that the reductase is the prostaglandin one.
- Borrowed: both equations and every constant in them, including the
  0.01 U lipid and 0.44 U NAD+ midpoints of the dehydrogenase and the
  dilute-limit reduction scale of the reductase.
- Assumed, and the caveat that matters: that both enzymes treat the
  lipoxin exactly as they treat the prostaglandin. Relative efficiencies
  between 15-oxo-LXA4 and 15-keto-PGE2 are reported in the literature on
  these oxidoreductases but no number for either is carried in this cell,
  so equality is the neutral choice rather than a claim, and it is what a
  measured pair of constants should replace first. Under that assumption
  the competition below is driven by amounts alone, which at least makes
  it interpretable.
- Lipoxin A4 starts empty and has no modelled source. Its synthesis is
  transcellular, from the 15-lipoxygenase and 5-lipoxygenase routes acting
  in sequence across two cells, and this cell has those lipoxygenases in
  l06_alox15 and l10_alox5 but not the sequence or the second cell. So the
  acid is declared, started at zero and given its policy here, its owner,
  and the branch is a conditional pulse in the way free DHA is in
  l11_alox12 and free DPAn-3 in l06b_dpa_n3_maresin. Whoever implements
  the biosynthesis should produce into this pool rather than declare a
  second one.
- Absent, and named so it is not read as zero: any receptor for the
  mediator. This cell has no FPR2/ALX, so the inactivation is modelled as
  removal from a pool and not as the loss of a signal, and no
  anti-inflammatory action is simulated by anything here. That is also why
  the claim about what the product does next is answered in terms of the
  shared enzymes rather than in terms of signalling.

Material and what another component sees
One eicosanoid backbone is counted once across the acid, the ketone and
the dihydro ketone. The first step spends one NAD+ for one NADH, the
second one NADPH for one NADP+, both from the shared pools, and each
enzyme is read and retained. Because both enzyme amounts appear linearly
in their rates and both are finite, adding lipoxin does not create
capacity: the prostaglandin route's 15-keto-PGE2 and dihydro product fall
as this one runs, and the NADPH this step takes is NADPH not available to
the thioredoxin and glutathione routes that draw on the same pool.

Comparison, once execution returns: supply PGE2 and follow the two
prostaglandin products, then add equal lipoxin A4 and follow all five
species with NAD+, NADH, NADPH and NADP+. The difference in the
prostaglandin products between the two runs is what sharing the enzymes
costs. Then vary the lipoxin pulse alone to see which of the two steps
becomes limiting first.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ptgr1 import ProstaglandinReduction, active as ptgr1
from runs.contributions.l03_hpgd import ProstaglandinOxidation, active as hpgd
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipoxinOxidation(ProstaglandinOxidation):
    source = (
        "Reactome R-HSA-2161844 and its predecessor, with PMID 8576264 and "
        "PMID 10837478 on lipoxin A4 metabolic inactivation: the C15 "
        "alcohol is dehydrogenated before the 13,14 reduction. Reuse "
        "l03_hpgd's equation, its measured PGE2 and NAD+ midpoints and its "
        "turnover unchanged. No lipoxin constant is carried here, so the "
        "enzyme is assumed to treat this substrate as it treats the "
        "prostaglandin; that is the assumption to replace. Protons "
        "buffered and reverse flux ignored, as in that module."
    )


class LipoxinReduction(ProstaglandinReduction):
    source = (
        "PMID 10837478 assigns the 13,14 reduction of the 15-oxo lipoxin "
        "to the same 15-oxoprostaglandin 13-reductase l01_ptgr1 carries. "
        "Reuse its equation and dilute-limit scale unchanged, with the "
        "same assumption of equal treatment of the two substrates and the "
        "same NADPH to NADP+ accounting. Cytosolic access and buffered "
        "protons, as there."
    )


# Three new states of one eicosanoid. Both enzymes, both cofactor pairs
# and their supplies, losses and ceilings belong to their own owners.
acid = cell.stock(cytosol, "lipoxin_a4", U)
keto = cell.stock(cytosol, "15_oxo_lipoxin_a4", U)
product = cell.stock(cytosol, "dihydro_15_oxo_lipoxin_a4", U)
parts: tuple[Component, ...] = (
    LipoxinOxidation(enzyme=hpgd, lipid=acid, keto=keto, oxidized=nad,
                     reduced=nadh).named("l06b_lipoxin_a4_dehydrogenation"),
    LipoxinReduction(active=ptgr1, keto=keto, product=product, reduced=nadph,
                     oxidized=nadp).named("l06b_lipoxin_a4_reduction"),
    # The entry pool carries a ceiling from the start, so a biosynthesis
    # route or a receptor can draw on it without adding a second policy.
    Access(pool=acid).named("l06b_lipoxin_a4_access"),
)
start: dict[Stock, Quantity] = {acid: 0 * U, keto: 0 * U, product: 0 * U}
