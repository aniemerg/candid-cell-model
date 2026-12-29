"""Which step makes muscle LIM protein positive for a myogenic factor.

P50461 (CSRP3, muscle LIM protein) with P23409 (MYF6, MRF4). PMID
9234731 (Kong, Flick, Kudla and Konieczny 1997, Mol Cell Biol
17:4750-4760; C2C12 myoblasts with overexpression and blockade, plus
binding and DNA-binding assays) reports that MLP is a muscle-specific
LIM-only factor present in both nucleus and cytoplasm, that
overexpressing it enhances skeletal myogenesis while blocking it
prevents terminal differentiation, and that the nuclear form
physically associates with the myogenic bHLH factors MyoD, MRF4 and
myogenin but not with E12, E47 or MEF2. The contact is through MLP's
first LIM motif and the conserved bHLH region. MLP also binds
MyoD:E47 heterodimers and increases their DNA-binding activity, and
since MLP has no functional activation domain the authors propose it
works as a cofactor that helps these factors reach their DNA elements.

So the positive step is a cofactor contact that improves DNA binding,
not an activation domain and not a change in the factor's amount. That
is what is built: a nuclear MLP cohort binds the existing myogenic
heterodimer, and the resulting ternary occupies a myogenic promoter
more readily than the bare dimer, driving the same output through the
same template step.

Which heterodimer, and why. The record names MyoD, MRF4 and myogenin
together, with no preference among them, and the cell's assembled,
promoter-competent heterodimer is the myogenin:E47 pair of
l07_myogenin, which l01_myog_chrnd already puts on the CHRND promoter.
That pair is used here as the family representative the record allows,
and the substitution is flagged: MYF6 has no pool of its own in this
cell and none is added, because adding one would need a transcription
and translation route the record says nothing about. The specificity
the record does establish is kept: the contact is with the bHLH
factor, so nothing binds E47 alone.

Two cohorts kept apart. l01_csrp3 owns the cytoplasmic CSRP3 that the
Z-disc and calcineurin route uses, with its own supply and loss. The
record describes nuclear and cytoplasmic forms and studies the nuclear
one, so a separate nuclear cohort is declared here with its own supply
and loss, as l12_cm_mmg keeps its own isoform apart from the other
myomegalin cohorts. No transit between the two is claimed, because the
record measures none; that is the obvious next step if one is wanted,
and it would make the Z-disc and promoter routes compete.

The magnitude is illustrative. The record reports increased DNA
binding without a number, so the ternary is given twice the bare
dimer's promoter association and the same dwell, as a sensitivity case
only, in the same spirit as the 2.5-fold gain l01_nme7 carries and the
0.9 and 0.6 binding fractions of l01_cdk5_tau. Setting it to one
collapses the ternary onto the dimer's own behaviour and is the right
control; the factor is one parameter in one place.

What another component sees. The ternary competes with the bare dimer
for the one CHRND promoter, and because it binds better it wins more
of it, so more delta-subunit message, more nascent delta and more
available delta for the fetal and adult endplate assembly of
l01_chrnd and l11_chrne. Each ternary also holds one myogenin:E47 pair
away from the MIR206 promoter of l07_myogenin and from the other
myogenic sites that draw on the same pair, so a cofactor that helps at
one promoter takes the factor from another, which is the comparison
worth running. The shared ribosome pool and the message decay of
runs.contributions.translation carry the rest, unchanged.

Units and provenance. Measured: the nuclear localization, the contacts
with MyoD, MRF4 and myogenin, the absence of contact with E12, E47 and
MEF2, the LIM and bHLH regions responsible, the binding to MyoD:E47
heterodimers, the increase in their DNA binding, and the absence of an
activation domain (PMID 9234731). Borrowed: 1/(U T) association and
0.5/T release from the l07_myogenin heterodimer exchange; the
permissive promoter capture and 2 T dwell of its MyogenicSite, reused
by subclass with the association raised; its MyogenicOutput template
step and the CHRND message of l01_myog_chrnd, both unchanged; a 10 T
free lifetime for the nuclear cohort, the scale the cell uses for free
nuclear factors. Assumed: one MLP per heterodimer, the twofold
illustrative gain, and the myogenin pair standing for the family. No
affinity, copy number or C2C12 measurement is converted to U or T.

Illustrative comparison, not a prediction. At the promoter and
heterodimer supply l01_myog_chrnd uses, give nuclear CSRP3 at 0, 0.5
and 1 U and compare the two occupied states, CHRND message, nascent
delta and the MIR206 occupancy that loses the same pair; the zero case
stands for the blockade and the raised case for the overexpression.
Then set the gain to one to separate the cofactor contact from the
binding advantage. Implemented and parse-checked only; not exercised
in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l01_myog_chrnd import message, site
from runs.contributions.l07_myogenin import MyogenicOutput, MyogenicSite, pair
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LimContact(Component):
    source = (
        "PMID 9234731 maps the contact to MLP's first LIM motif and "
        "the conserved bHLH region, and reports no contact with E12, "
        "E47 or MEF2, with no affinity or stoichiometry. Assume one "
        "MLP per heterodimer and borrow the 1/(U T) association and "
        "0.5/T release of the l07_myogenin heterodimer exchange. The "
        "pair is returned whole on release, and MLP contributes no "
        "activation domain of its own, which the record establishes."
    )
    cofactor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * cofactor * dimer,
                 per_cycle=[spend(1, cofactor), spend(1, dimer), form(1, ternary)],
                 publish_extent=True)
    leave = cycle(rate=off * ternary,
                  per_cycle=[spend(1, ternary), form(1, cofactor), form(1, dimer)])


class CofactorSite(MyogenicSite):
    source = (
        "PMID 9234731 reports increased DNA binding by the "
        "MLP-bound heterodimer and gives no magnitude. Reuse the "
        "l07_myogenin permissive capture and 2 T dwell with the "
        "association doubled, as an illustrative sensitivity case "
        "only; setting it back to the bare value is the control. The "
        "promoter and its output are the same ones l01_myog_chrnd "
        "uses, so the two occupancies compete for one site."
    )


cofactor = cell.stock(nucleus, "nuclear_csrp3", U)
ternary = cell.stock(nucleus, "csrp3_myogenin_e47", U)
occupied = cell.stock(nucleus, "chrnd_csrp3_myogenin_e47", U)
states = (cofactor, ternary, occupied)
parts: tuple[Component, ...] = (
    # The nuclear cohort is claimed by the LIM contact and by its own loss,
    # and the ternary by that contact's release and by promoter binding, so
    # each takes the one policy of this file. The heterodimer keeps the
    # policy l12_myf5 holds over it and the CHRND promoter the one this
    # change adds to l01_myog_chrnd; neither gets a second one here, and the
    # cytoplasmic CSRP3 of l01_csrp3 is untouched.
    RemodelerAccess(pool=cofactor).named("l12b_nuclear_csrp3_access"),
    RemodelerAccess(pool=ternary).named("l12b_csrp3_myogenin_e47_access"),
    LimContact(cofactor=cofactor, dimer=pair, ternary=ternary).named("l12b_csrp3_bhlh_contact"),
    CofactorSite(free=ternary, vacant=site, bound=occupied, opened=ac.opened,
                 closed=ac.closed, association=2 / (U * T)).named("l12b_csrp3_chrnd_site"),
    MyogenicOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=occupied, message=message).named("l12b_csrp3_chrnd_output"),
    synthesis(cofactor, 0 * U / T,
              source="No CSRP3 translation in the cell yet, and l01_csrp3 owns the cytoplasmic "
                     "cohort. Optional nuclear pulse; zero unless a run supplies it."),
    degradation(cofactor, 0.1 / T,
                source="No measured nuclear CSRP3 half-life. Borrow the 10 T free lifetime the "
                       "cell uses for free nuclear factors. Bound cofactor is not retired."),
)
# Count one myogenin:E47 pair across its free pool, the MIR206 site, the bare
# CHRND state, the ternary and this occupied state, and one nuclear CSRP3
# across its free pool, the ternary and the occupied state.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
