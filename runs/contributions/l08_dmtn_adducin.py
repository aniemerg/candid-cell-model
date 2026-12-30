"""Dematin takes adducin out of the junction pool.

R-HSA-5226999 is the binding of DMTN by the ADD1:ADD3 adducin complex.
The adducin side is already here: l12_adducin owns CPX-2638 available
adducin, its reversible spectrin association and the spectrin-actin cap,
and l01_add1 marks the same free pool with ROCK2 to double junction
capture. Dematin is absent, so the binding the event records has no
representation and the adducin pool has only its capping fates.

What becomes limiting and what sees it. Free adducin is the contested
partner: every complex formed here is one tetramer that cannot be
phosphorylated by ROCK2 in l01_add1 and cannot cap a spectrin-actin
junction in l12_adducin, so junction protection falls at fixed spectrin
and filament. The pool already carries one allocation policy, declared
with the ROCK2 draw in l01_add1, so none is added here and the two
draws are split by it.

Evidence and its limits. The interaction is the event's own assertion,
from its references (PMID 12951058, 1840603, 18347014, 7615546);
PMID 18347014 (Khan et al., J Biol Chem 2008) reports dematin and
adducin binding the GLUT1 cytoplasmic domain in the human erythrocyte
junctional complex, which places the two proteins in one assembly but
does not fix how many dematin subunits one adducin tetramer holds. One
dematin per tetramer is taken as the minimal reading and is flagged as
unresolved. No functional sign is asserted beyond occupancy: the complex
is modelled as sequestration, which follows from binding alone, and not
as an effect on actin binding, for which no measurement was found. The
hepatocyte total of 6.28e+04 ADD1 copies (PMID 35579278, EV2 Tab3 row
4176) is of record and sets neither U nor the accessible tetramer
fraction; dematin was not quantified there.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_adducin import available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DematinContact(SkaPairing):
    source = (
        "P35611 with Q9UEY8, R-HSA-5226999. No association rate or "
        "affinity was found for this contact, so borrow the transient "
        "1/(U T) encounter and 0.5/T release the cell uses for other "
        "surface and skeletal contacts, as l11_stom does for stomatin on "
        "GLUT1 and l05_arfgap1_p24 for cargo on the GAP. Reversible, with "
        "both partners returned on release."
    )


dmtn = cell.stock(cytosol, "free_dmtn", U)
paired = cell.stock(cytosol, "dmtn_cpx2638", U)
parts: tuple[Component, ...] = (
    DematinContact(first=dmtn, second=available, pair=paired).named("l08_dmtn_adducin_contact"),
    # Optional pulse, matching the junction cohort of l12_adducin, where
    # spectrin sites, available adducin and the cap all start empty: the
    # standing cell is unchanged until the cohort is supplied. No
    # Translation exists for DMTN, so a supply rate would absorb
    # transcription, translation and skeletal recruitment together; it is
    # left at zero so the pulse is closed, as l12_adducin's is.
    synthesis(dmtn, 0 * U / T, source="Optional closed dematin pulse with the junction cohort."),
    degradation(dmtn, 0.05 / T, source="Assume 20 T free lifetime, protected while bound."),
)
# Accounting: dematin is conserved over free, paired and its loss, which
# reaches the free form only, and adducin over available, marked, both
# caps and this complex. Nothing is consumed by the contact itself.
# Illustrative comparison, not a prediction: with the l12_adducin cohort
# and RhoA input fixed, vary free dematin and read protected junctions
# and ROCK2-marked tetramers together. Implemented without execution;
# no run has exercised this.
start: dict[Stock, Quantity] = {dmtn: 0 * U, paired: 0 * U}

parts = (*parts, *shared_draws(dmtn))
