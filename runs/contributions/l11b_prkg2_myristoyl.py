"""N-myristoylation is what puts PRKG2 on the apical membrane in the first place.

UPM-Q13237 asks which compartment or binding surface gains the
myristoylated form of PRKG2 and how that changes a reaction there or at
its origin, with the protein conserved across states.

Source. UniProtKB 2026_04 Q13237 lists myristoylation as a PTM with
PMID 8636133 and gives apical cell membrane as a subcellular location.
That reference is Vaandrager, Ehlert, Jarchau, Lohmann and de Jonge,
J Biol Chem 1996, 271(12):7025-9, "N-myristoylation is required for
membrane localization of cGMP-dependent protein kinase type II":
measured in transfected cells, wild-type PKG II is membrane-associated
while the Gly2 mutant that cannot be myristoylated stays soluble, so the
single N-terminal myristate is what gives this kinase its membrane
compartment. Measured here: the requirement and the direction. Not
measured: any rate, the fraction modified, or the apical targeting step
that follows the lipidation.

What it fixes. l12_prkg2 declares the kinase directly as
`apical_prkg2_subunit_equivalents` with an optional supply at 0 U/T, and
l11_cftr_pkg and l06_prkg2_pts read that same pool. The cell therefore
had the membrane-localized form with no step that makes it. This file
adds the step, from a cytosolic, unmyristoylated precursor cohort that
it owns, and reuses the myristoylation machinery already in the cell
rather than building a second one: NMT1 (`active_nmt1`) and myristoyl-CoA
(`myristoyl_coa`) from l06_lamtor1, which in turn gets its C14 from
ABHD3-released free myristate (l10_abhd3) through the ACSL ligation of
l05_stearate, and returns one CoA per transfer.

What another component sees. Every anchored subunit equivalent this step
produces joins the pool that l12_prkg2's ApicalMarking spends ATP from
to mark HSPB1 Ser82, that l11_cftr_pkg uses to prime apical CFTR for
chloride transfer, and that l06_prkg2_pts reads. At its origin in the
cytosol, one myristoyl-CoA is consumed per anchored kinase and one CoA
returned, so the same C14 pool that LAMTOR1 anchoring draws on is now
shared with this route. The whole route is conditional: NMT1 is an
optional 0 U/T delivery in l06_lamtor1 and myristoyl-CoA is only made
once free myristate is released, so with neither supplied nothing here
moves, and the precursor pulse simply decays.

Conservation and irreversibility. The subunit equivalent is moved from
the cytosolic to the apical stock and never consumed. No reverse step is
offered: N-myristoylation forms a stable amide bond at the N-terminal
glycine and is not known to be reversed, unlike the S-acylation that
l11_abhd17a removes. The apical form keeps l12_prkg2's own 0.1/T loss;
this file owns one matching loss for the cytosolic precursor so the
unanchored form is not immortal, and no synthesis, since the precursor
is a declared pulse rather than a modeled translation product.

Rates. Borrowed: the 0.5/(U U T) NMT1 transfer coefficient that
l06_lamtor1's AnchorMaturation uses for its own N-myristoylation leg, so
the two acceptors are on one scale; no PRKG2-specific rate exists.
Assumed: a 0.5 U cytosolic precursor pulse, matching l08_atl1's and
l12_prkg2's convention of a finite optional cohort, and a 0.1/T loss for
it, borrowed from l12_prkg2's membrane lifetime. The apical targeting
that follows lipidation is absorbed into this one step, which therefore
reports lipidation and arrival together; separating them would need an
apical delivery route that the cell does not yet have.

A policy is added with the myristoyl-CoA stock, in l06_lamtor1, its
declaring file, because LAMTOR1 anchoring and this transfer now both
spend it.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_stearate import coa
from runs.contributions.l06_lamtor1 import c14, nmt
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_prkg2 import kinase as apical
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ApicalAnchoring(Component):
    source = (
        "Q13237 PTM myristoylation with PMID 8636133 (Vaandrager et al., "
        "J Biol Chem 1996, transfected cells): wild-type PKG II is "
        "membrane-associated and the Gly2 mutant that cannot be "
        "myristoylated remains soluble, so the N-terminal myristate gives "
        "this kinase its apical membrane compartment. Measured: the "
        "requirement and direction. Borrowed: NMT1 abundance, the "
        "myristoyl-CoA donor and the 0.5/(U U T) transfer coefficient from "
        "l06_lamtor1's AnchorMaturation, so both acceptors sit on one "
        "scale. Assumed: one effective site per subunit equivalent, and "
        "that apical targeting follows the transfer fast enough to be "
        "absorbed into this step rather than modeled as a separate route. "
        "The enzyme is read and retained, one myristoyl-CoA is spent and "
        "one CoA returned per anchored kinase, and the kinase itself is "
        "moved between compartments, never consumed. No reverse step: the "
        "N-terminal amide is stable, unlike reversible S-acylation."
    )
    nmt: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    attach = cycle(rate=transfer * nmt * precursor * donor,
                   per_cycle=[move(1, precursor, anchored), move(1, donor, carrier)],
                   publish_extent=True)


precursor = cell.stock(cytosol, "cytosolic_prkg2_subunit_equivalents", U)
parts: tuple[Component, ...] = (
    ApicalAnchoring(nmt=nmt, precursor=precursor, anchored=apical, donor=c14,
                    carrier=coa).named("l11b_prkg2_apical_anchoring"),
    # Two draws on the precursor, the transfer above and the loss below, so the
    # policy belongs here with the stock.
    Access(pool=precursor).named("cytosolic_prkg2_access"),
    degradation(precursor, 0.1 / T, source="Borrow l12_prkg2's 10 T membrane lifetime for the "
                "unanchored form so the precursor pulse is not immortal. Assumed; no PRKG2 "
                "half-life is supplied with this claim."),
)
start: dict[Stock, Quantity] = {precursor: 0.5 * U}
