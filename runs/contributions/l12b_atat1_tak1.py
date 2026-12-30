"""Which step raises ATAT1's effect on alpha-tubulin: a kinase on the enzyme.

Q5SQI0 (ATAT1, alpha-TAT1) with the alpha-tubulin it acetylates. PMID
29703898 (Shah et al. 2018, Nat Commun 9:1696; cells, kinase assays,
mutants and intracerebral injection of a TAK1 inhibitor) reports that
TAK1 binds alpha-TAT1 and phosphorylates it at Ser237, that this
raises its catalytic activity, that a phosphomimetic mutant produces
microtubule hyperacetylation while an alanine mutant does not, that
brain tissue carries some of the highest TAK1-dependent alpha-TAT1
activity, and that a TAK1 inhibitor lowers it in vivo.

The acetylation itself is already here, so this adds its control.
l01_atat1 owns the enzyme pool, its supply and its loss, and acetylates
one representative luminal K40 per cytoplasmic KRIT1 site, spending an
acetyl donor and releasing CoA, with a measured consequence it carries
through: an acetylated site survives twice as long under load, and the
marked lattice is what KRIT1 is retained on and what HDAC6
(l01_hdac6), GJA1 tracks (l01_gja1_tracks), GAS2L3 and BEX4 read.
l12_atat1 adds the soluble-dimer branch and l12_ap2_atat1 the
pit-recruited cohort. None of them has anything that changes the
enzyme's activity, which is what this record measured, so that is the
distinct step built here: a phosphorylated enzyme species that works
faster than the unphosphorylated one.

How the activity change is expressed. The phosphorylated enzyme is a
separate species, moved out of the pool l01_atat1 reads, so a molecule
is either working at the base rate there or at the raised rate here,
never both, and the total enzyme is conserved across the two forms and
across the pit and soluble routes. That is what makes this a change in
activity rather than an extra enzyme. The reverse step returns the
phosphate to the shared cytosolic pool and the enzyme to the base
species, and the phosphorylated form is not retired here: l01_atat1
owns the single loss for this enzyme, and the record gives no half-life
for either form.

The magnitude is illustrative. The record shows a direction, higher
activity and hyperacetylation, and gives no fold change, so the raised
species is given twice the base transfer coefficient as a sensitivity
case only, in the same spirit as the 2.5-fold gain of l01_nme7. Setting
the gain to one makes phosphorylation inert and is the control that
separates the contact from the activity change, which is what the
Ser237 alanine mutant did.

Which kinase pool, and what it absorbs. The cell's TAK1 is the TAB2
pair of l09_tab2, which that module owns and allocates; it is read here
as a catalyst and is not consumed, so nothing is taken from the routes
that depend on it. The fixed, optional supply that l01_atat1 gives the
enzyme still absorbs all of the enzyme's own production, and the
effective reset rate here absorbs an unidentified phosphatase, which
the record does not name. The brain enrichment of the record is
represented only by a run choosing to supply the kinase pair.

What another component sees. More phosphorylated enzyme means more
acetylated K40 at the same donor supply, so more retained KRIT1 and
less mobile KRIT1 for ICAP-1, fewer damaged sites because acetylated
ones break at half the rate, and more substrate for HDAC6 recycling;
it also spends more acetyl donor from the pool l01_naa80 owns and
returns more CoA, which the other acetyl-consuming routes see. The AKT
and cell-growth arm of the record is reached through microtubules by a
route the record does not resolve, so it is recorded and not modeled.

Units and provenance. Measured: the TAK1 contact, the Ser237 site, the
rise in catalytic activity, and the mutant and inhibitor results (PMID
29703898). Borrowed: the 1/(U^2 T) transfer coefficient, the acetyl
donor and CoA accounting and the site pools of l01_atat1, reused so a
revision there reaches the raised species too; the 1/(U^2 T)
phosphotransfer form at unit kinase and ATP that l01_atat1 itself
borrows from NAA80; the kinase allocation of l09_tab2. Assumed: one
phosphate per enzyme, a 10 T effective reset standing for an
unidentified phosphatase, and the twofold gain. No Km, copy number or
mouse measurement is converted to U or T, and l12_atat1's note that the
reported acetyl-CoA and tubulin Km values do not calibrate these units
holds here too.

Illustrative comparison, not a prediction. At the donor and site supply
l01_atat1 uses, give the TAB2:TAK1 pair at 0, 0.5 and 1 U and compare
the two enzyme species, marked lattice, damaged sites, retained KRIT1
and acetyl donor spent; the zero case stands for the inhibitor and the
raised case for the phosphomimetic. Then set the gain to one, which
stands for the alanine mutant. Implemented and parse-checked only; not
exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_atat1 import active, marked as lattice
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l09_tab2 import recruited as tak1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_krit_tracks import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ser237Transfer(Component):
    source = (
        "PMID 29703898 gives the TAK1 contact, the Ser237 site and the "
        "rise in activity, with no rate, affinity or phosphatase. "
        "Borrow the 1/(U^2 T) transfer at unit kinase and ATP that "
        "l01_atat1 itself takes from NAA80, with one phosphate per "
        "enzyme and protons buffered. The kinase pair is read and not "
        "consumed, so l09_tab2 keeps it. The reset is an effective 10 T "
        "first-order return that absorbs an unidentified phosphatase "
        "and releases its phosphate to the shared cytosolic pool. "
        "l01_atat1 owns the single loss for this enzyme, so the "
        "phosphorylated form is not retired here."
    )
    kinase: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * enzyme * atp,
                 per_cycle=[move(1, enzyme, phospho), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=recovery * phospho,
                  per_cycle=[move(1, phospho, enzyme), form(1, pi)], publish_extent=True)


class RaisedAcetylation(Component):
    source = (
        "The raised species acetylates the same representative luminal "
        "K40 per KRIT1 site as l01_atat1, spending one acetyl donor and "
        "releasing one CoA, at that module's 1/(U^2 T) transfer times "
        "an illustrative gain of two. The record shows higher activity "
        "and hyperacetylation and gives no magnitude, so the gain is a "
        "sensitivity case; at one it reproduces the base species "
        "exactly, which is the Ser237 alanine control. The site pools "
        "keep the allocation l01_atat1 declares over them and the "
        "damage and KRIT1 retention steps there are untouched, so the "
        "marked sites this makes are the same ones in every respect."
    )
    phospho: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # ATAT1 Q5SQI0, human apparent Km 2.2 uM for acetyl-CoA, PMID 21068373, 23071314.
    # Assume 100 micromolar per U for acetyl_coa. Retain the original low-substrate slope.
    apparent_atat1_acetyl = parameter(0.022 * U, within=(1e-8, 100000))
    mark = cycle(rate=(gain * transfer * phospho * bare * acetyl)
                 * apparent_atat1_acetyl / (apparent_atat1_acetyl + acetyl),
                 per_cycle=[move(1, bare, modified), move(1, acetyl, cofactor)],
                 publish_extent=True)


phospho = cell.stock(cytosol, "atat1_pser237", U)
parts: tuple[Component, ...] = (
    # The enzyme pool keeps the policy this change adds to l01_atat1, the
    # site and marked pools keep that module's shares, the kinase pair keeps
    # the one l09_tab2 holds, and the donor, CoA, ATP and phosphate pools
    # keep theirs. The phosphorylated species declared here is claimed only
    # by its own reset, so it needs none, and it gains no supply or loss.
    Ser237Transfer(kinase=tak1, enzyme=active, phospho=phospho, atp=atp_c, adp=adp_c,
                   pi=phosphate_c).named("l12b_atat1_ser237_transfer"),
    RaisedAcetylation(phospho=phospho, bare=sites, modified=lattice, acetyl=donor,
                      cofactor=coa).named("l12b_atat1_raised_acetylation"),
)
# Count one ATAT1 across the base pool, this phosphorylated species, the
# soluble branch of l12_atat1 and the pit complex of l12_ap2_atat1, one
# phosphate on each raised enzyme until reset, and one acetyl spent with one
# CoA returned per K40 marked by either species.
start: dict[Stock, Quantity] = {phospho: 0 * U}
