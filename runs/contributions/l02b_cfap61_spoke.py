"""CFAP61 made at CEP112 granules is taken up by the competent RSPH3
stalk, so it leaves the pool three other mechanisms draw on and the
radial spoke precursor gains a CFAP61-dependent route.

Already present, and what is new. runs.contributions.l04_cep112 covers
the CEP112 side of this record (Zhang 2024 Nat Commun 15:8465, PMID
39349455, human CEP112 patients and Cep112-deficient mice): CEP112
condensate slots bind the CFAP61 and FSIP2 messages and translate
them. Repeating that would duplicate it. What is missing is the other
end: the CFAP61 chain that module makes has no consumer at all, only a
0.05/T loss, so the translation it models changes nothing downstream.
This module gives that chain a destination and makes its supply matter.

Measured for CFAP61 (UniProt Q8NHU2, 2026_04). Human airway cilia
proteomics places CFAP61 in the cilium axoneme (PubMed:28282151).
Sperm flagellum assembly requires it (PubMed:34792097,
PubMed:35174165, human infertility cohorts). By similarity to mouse
Q8CEL2, the entry gives it an essential role in forming the radial
spokes of the flagellum axoneme, makes it a component of axonemal
radial spokes, lists RSPH3A and RSPH9 among its partners, and places
it at the manchette of elongating spermatids. Borrowed from that
by-similarity annotation, not measured in human: the direct RSPH3
contact and the spoke-component role.

Reconciling the two reported locations. The record pairs cytoplasmic
CEP112 at the centrosome with CFAP61 in the cytoplasm and the
flagellum axoneme. Only the cytoplasmic, pre-delivery cohort is
modeled here, the same choice runs.contributions.l12b_rsph3_iqub made
for RSPH3 and for the same reason: that is where the cell keeps the
competent stalk and where CEP112 translation puts the new CFAP61. The
axoneme is reached through the existing route, l01_nme5 completing the
precursor with NME5, l01_armc2 and KIF3 shipping it, l12_iqub docking
it and l12_ccdc39 closing spoke sets.

Which partner, and why. RSPH3A and RSPH9 are both listed. RSPH3 is
used because l12b_rsph3_iqub declares a competent cytoplasmic stalk
pool with its own allocation policy, which is the pre-delivery
compartment this contact belongs in, while RSPH9 sits in the spoke
head route of l01_rsph4a that feeds the precursor from the other side.
CFAP91/MAATS1, the partner the same annotation names first, has no
stock in this cell and none is invented here.

What changes over time: new CFAP61 pairs reversibly with competent
RSPH3, and the pair matures into the RS1 precursor, carrying both
subunits with it.

What another component sees, by stock:

* runs.contributions.l12b_rsph3_iqub owns spoke_competent_rsph3. Three
  of its own parts already draw on it, the IQUB:calmodulin guard, the
  ERK arm and its buffered maturation; pairing with CFAP61 is a fourth
  claim on the same pool, sharing through the policy that file already
  declares. So CFAP61 supply now bids against the guard that keeps
  phospho-ERK off the stalk.
* runs.contributions.l04_cep112 owns the CFAP61 chain. Its own loss was
  the only draw on that pool, so it now carries the finite share policy
  a second consumer needs, declared in its own file.
* runs.contributions.l01_nme5 owns rs1_without_nme5 and spends it to
  attach the NME5 complement. This module adds to it, so more CFAP61
  means more RS1 cargo for l01_armc2, more docked spokes and more beat
  ATP demand in l12_spokes. Nothing here is spent from that pool, so no
  policy of its own is touched.

For the l12b_rsph3_iqub author. Its StalkMaturation flows the stalk
into the same precursor at 0.1/T with "the remaining RS1 subunits
buffered", and CFAP61 was one of those. Now that CFAP61 has a producer,
the two routes run side by side and the precursor pool mixes
CFAP61-complete units from here with buffered units from there. That
overlap is deliberate and visible rather than silent: the background
flow is the CFAP61-independent approximation, and it is the rate to
reduce if CFAP61 turns out to be strictly required for the stalk to
mature. It is not reduced here, because that would change a rate in
another owner's file in a run nobody can exercise yet.

Conditional on the relevant state. The whole route needs an elongating
spermatid cohort: l04_cep112 slots and a cfap61 template on one side,
a competent RSPH3 pulse on the other. Both are zero in the default
cell, so nothing runs without them.

Suggested comparison, once runs are enabled again: at a fixed RSPH3
pulse and fixed CEP112 slots, vary the cfap61 template against the
fsip2 template and read competent RSPH3, guarded RSPH3, the RS1
precursor and completed spoke sets. Nothing here predicts a flagellum
or a fertility outcome.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_nme5 import first
from runs.contributions.l04_cep112 import cfap61_protein
from runs.contributions.l09_turnover import Access
from runs.contributions.l12b_rsph3_iqub import stalk
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpokeSubunitUptake(Component):
    """One CFAP61 per competent RSPH3 stalk, carried into the precursor."""

    source = (
        "UniProt Q8NHU2, 2026_04: CFAP61 is a component of axonemal "
        "radial spokes and interacts with RSPH3A, both by similarity "
        "to mouse Q8CEL2; its essential role in radial spoke formation "
        "is by similarity to the same entry, with human sperm "
        "flagellum requirement from PubMed:34792097 and "
        "PubMed:35174165 and human ciliary axoneme localization from "
        "PubMed:28282151. Borrowed, not measured in human: the direct "
        "stalk contact. No affinity, stoichiometry or residence time "
        "exists in any of them, so none is taken. Assumed: one CFAP61 "
        "per RSPH3 stalk. Borrowed: 1/(U T) association and the 2 T "
        "dwell that l01_armc2, l12_iqub and l12b_rsph3_iqub all use "
        "for spoke contacts, so this contact is on the same footing as "
        "the IQUB guard it now bids against. Borrowed: the 0.1/T "
        "maturation of l12b_rsph3_iqub.StalkMaturation, so the "
        "CFAP61-dependent and the buffered route take the same time "
        "and any difference between them comes from CFAP61 supply "
        "rather than from a rate nobody measured. What the maturation "
        "step absorbs: every other RS1 subunit except NME5, which "
        "l01_nme5 attaches next, stays buffered exactly as it was "
        "there; only CFAP61 is resolved. Both subunits leave with the "
        "precursor, so nothing is returned on maturation, while "
        "release before maturation returns both."
    )
    stalk: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    maturation = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=association * stalk * subunit,
        per_cycle=[move(1, stalk, paired), spend(1, subunit)],
        publish_extent=True,
    )
    leave = cycle(
        rate=off * paired,
        per_cycle=[move(1, paired, stalk), form(1, subunit)],
    )
    mature = cycle(
        rate=maturation * paired,
        per_cycle=[spend(1, paired), form(1, precursor)],
        publish_extent=True,
    )


# Owned here: the paired stalk only. The competent stalk stays with
# l12b_rsph3_iqub, the CFAP61 chain with l04_cep112, the precursor with
# l01_nme5. No synthesis is declared for CFAP61: l04_cep112 already
# makes it with a Translation, so adding one here would give the same
# protein two producers. No degradation either: that file owns the
# chain's loss, and the paired state is treated as protected while it
# is on the stalk, the same way l12b_rsph3_iqub protects its own
# occupied states. Zero is a stated starting condition, not an unknown.
paired = cell.stock(cytosol, "rsph3_cfap61", U)
parts: tuple[Component, ...] = (
    # Two cycles here spend the paired pool, release and maturation, so
    # it carries the one finite ceiling of its owner.
    Access(pool=paired).named("l02b_rsph3_cfap61_access"),
    SpokeSubunitUptake(stalk=stalk, subunit=cfap61_protein, paired=paired,
                       precursor=first).named("l02b_cfap61_spoke_uptake"),
)
start: dict[Stock, Quantity] = {paired: 0 * U}
