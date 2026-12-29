"""Q5VW36 FOCAD maintains the SKIC2 and SKIC3 levels the SKI complex needs.

What is limiting. l04_skic3 builds human SKI (CPX-2736) from one SKIC2
helicase, one SKIC3 scaffold and two SKIC8, and gives each free subunit a
0.1 U/T supply and a 0.1/T first-order loss, so the free pools, not the
assembly step, set how much SKI there is. PMID 35864190 (Moreno Traspas,
Teoh, Wong, ... Reversade, Nat Genet 2022;54:1214-26) identifies what
holds those pools up: in patients' primary cells and in CRISPR-Cas9
FOCAD-inactivated human hepatic cell lines, "FOCAD deficiency compromises
the SKI mRNA surveillance pathway by reducing the levels of the RNA
helicase SKIC2 and its cofactor SKIC3". The entry's function lead states
the same, and names the liver, which is the tissue this cell's copy
numbers are scaled from.

What changes and what another component sees. FOCAD associates
reversibly with free SKIC2 and with free SKIC3, one each. A subunit in
the FOCAD complex is out of the free pool, so it escapes that pool's
0.1/T loss, and it returns to the same free pool on release, where
SkiAssembly can take it. Raising FOCAD therefore raises the standing
SKIC2 and SKIC3 available for assembly, raises assembled SKI, and through
l04_dis3l raises SKI-assisted 3'-5' decay relative to the XRN1 route and
the SKI7 recruitment that module compares. The two subunits compete for
one FOCAD cohort, so FOCAD is also the shared quantity that couples them:
loading SKIC2 withholds FOCAD from SKIC3 and the reverse, which matters
because the complex needs both at 1:1 and either one can become limiting.
No subunit is created or destroyed here, and FOCAD is returned unchanged
and reusable.

Context. available_focad is a conditional cytosolic cohort, absent by
default, so an unsupplied run reproduces the FOCAD-deficient state the
record describes and leaves the l04_skic3 and l04_dis3l balance exactly
as it is. The cell's own hepatic scaling is the right setting for this,
since the record's phenotype is hepatic.

Measured, borrowed, assumed.
  Measured: that FOCAD loss lowers SKIC2 and SKIC3 protein levels, in
    human patient primary cells and human hepatic cell lines with the
    gene inactivated, and that this compromises SKI-dependent mRNA
    surveillance (PMID 35864190). FOCAD's cytosolic and focal-adhesion
    localisation (PMID 22427331, IDA) places it in the compartment the
    free subunits occupy; the focal-adhesion pool is not modelled.
  Borrowed: the 1/(U T) association and 0.25/T release this cell uses for
    its other reversible 1:1 cytosolic contacts, and the 0.05/T free
    lifetime used for other conditional adaptor cohorts.
  Assumed: everything about the form of the protection. The records give
    a level dependency, not a contact: no stoichiometry, affinity, or
    rate for FOCAD with either subunit, and no demonstration that the
    protection is steric. One FOCAD per subunit and equal affinity for
    the two are assumed because nothing distinguishes them.

What this form absorbs, and the alternative it does not exclude. The
measured result is "levels fall without FOCAD", which a protective
association reproduces by keeping subunits out of the free pool's loss
term. FOCAD could instead act on their production, or on a specific
protease or ubiquitin route; the abstract does not say which, and the
proteostatic route itself is not identified. Protection from the existing
first-order loss was chosen because synthesis of these subunits already
has one owner in l04_skic3 and a second source would duplicate it, and
because this cell represents no SKIC2- or SKIC3-specific degradation
machinery to slow. The held state is modelled as fully out of assembly
as well as out of loss, which is the conservative reading: whether a
FOCAD-bound subunit can still enter the complex is unknown here, not
zero, so protection and withholding are deliberately coupled and the net
effect on assembled SKI is what a run would have to show. CCL2
overproduction, the albumin drop and the CCR2 axis in the same record
are downstream of the hepatocyte injury phenotype and are not inferred.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_skic3 import skic2, skic3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SubunitProtection(Component):
    """One FOCAD holds one free SKI subunit, sheltering it from free loss.

    The held state counts one FOCAD and one subunit. Binding removes the
    subunit from the free pool that l04_skic3 charges 0.1/T against and
    that SkiAssembly draws on; release returns it to that same pool
    unchanged, so the only thing this changes is how long a subunit
    survives before assembly. FOCAD is retained and reused.
    """
    receptor: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * subunit,
                 per_cycle=[move(1, subunit, held), spend(1, receptor)],
                 publish_extent=True)
    release = cycle(rate=dissociation * held,
                    per_cycle=[move(1, held, subunit), form(1, receptor)])


focad = cell.stock(cytosol, "available_focad", U)
held_helicase = cell.stock(cytosol, "focad_skic2", U)
held_scaffold = cell.stock(cytosol, "focad_skic3", U)
parts: tuple[Component, ...] = (
    SubunitProtection(receptor=focad, subunit=skic2,
                      held=held_helicase).named("l02b_focad_skic2_hold"),
    SubunitProtection(receptor=focad, subunit=skic3,
                      held=held_scaffold).named("l02b_focad_skic3_hold"),
    # Both subunits draw on one FOCAD cohort. One policy, here with its owner.
    Access(pool=focad).named("l02b_available_focad_access"),
    synthesis(focad, 0 * U / T,
              source="Conditional cytosolic FOCAD cohort. Absent by default, which is "
                     "the FOCAD-deficient state of PMID 35864190. Assumed."),
    degradation(focad, 0.05 / T,
                source="Borrow the 20 T free lifetime used for other conditional "
                       "adaptor cohorts here. Not measured for FOCAD."),
)
# No change to l04_skic3: unassembled_skic2 and available_skic3 keep their
# single declaration, starting amount, Access policy, supply and loss there,
# and this module only adds a second demand on each. Vary available_focad at
# fixed subunit supply and compare standing free SKIC2 and SKIC3, assembled
# SKI, and the DIS3L against XRN1 split of l04_dis3l.
start: dict[Stock, Quantity] = {focad: 0 * U, held_helicase: 0 * U, held_scaffold: 0 * U}
