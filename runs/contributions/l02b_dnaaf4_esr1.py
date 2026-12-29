"""Q8WXU2 DNAAF4 (DYX1C1). Its supported client here is the
estradiol-bound estrogen receptor, and holding it shortens its life.

The question asks which supported client this factor acts on. The entry's
function lead is axonemal dynein assembly, which needs a motile cilium
this cell does not have, but its one IDA annotation, GO:0061136
regulation of proteasomal protein catabolic process, comes from PMID
19423554 (Massinen, Tammimies, Tapia-Páez, Matsson, Hokkanen, Söderberg,
Landegren, Castrén, Kere, Hum Mol Genet 2009;18:2802-12), and that record
names the client. It reports that DYX1C1 interacts with both ERalpha and
ERbeta *in the presence of 17beta-estradiol*, shown by co-localisation,
co-immunoprecipitation and proximity ligation, that over-expressing
DYX1C1 lowers endogenous ERalpha and exogenous ERbeta protein levels, and
that the transcriptional response to 17beta-estradiol falls with them.
Its stated mechanistic context is that DYX1C1 binds the U-box ligase CHIP
(STUB1), which itself degrades both receptors.

Where this attaches. l02_esr1_chaperone loads estradiol onto the
HSP90/p23-held receptor and releases esr1_e2, the liganded monomer, which
its own `enter` step dimerises into the active_esr1_dimers of l04_esr1,
where the dimer drives TFF1 transcription. esr1_e2 is therefore both the
species the record's interaction requires, since it exists only after
estradiol loading, and the species whose loss lowers the estradiol
transcriptional response the record measured. The conditionality needs no
new gate: with no estradiol there is no esr1_e2 and this route is off.

What changes and what another component sees. One DNAAF4 binds one
esr1_e2 reversibly. STUB1, already in this cell as the ligase of
l09_stub1_pten, l09_stub1_erbb2 and l09_stub1_smad3, then polyubiquitinates
the held receptor using three charged ubiquitins from l09_uba1, returning
DNAAF4 for reuse, returning the discharged E2 to the l08_pex5l_tag pool
and retaining the ligase. The receptor leaves esr1_e2 as polyub_esr1_e2,
so fewer liganded monomers reach `enter`, fewer active_esr1_dimers form,
and TFF1 occupancy and induced RNA in l04_esr1 fall. DNAAF4 supply is the
quantity that sets how much of the liganded receptor survives, and it
also now competes with nothing else for STUB1 beyond the three clients
that ligase already serves, so adding DNAAF4 draws STUB1 away from PTEN,
ERBB2 and SMAD3.

Measured, borrowed, assumed.
  Measured: the estradiol-dependent DYX1C1 interaction with ERalpha and
    ERbeta, the fall in receptor protein on DYX1C1 over-expression, and
    the reduced transcriptional response to 17beta-estradiol (PMID
    19423554, human cell lines plus primary rat hippocampal neurons for
    the endogenous complexes). The DYX1C1-CHIP association and CHIP's own
    degradation of both receptors are that record's stated basis for
    routing this through STUB1.
  Borrowed: the 1/(U T) docking and 0.5/T escape, and the three-ubiquitin
    transfer with the discharged E2 returned, that l09_stub1_pten set for
    the other STUB1 clients, so this client sits on the same scale as
    the rest.
  Assumed: one DNAAF4 per receptor, with no stoichiometry, affinity or
    rate in the record; that DNAAF4 presents the receptor rather than
    being consumed, which the over-expression result implies but does not
    prove; and that the ligase is retained rather than held and released
    per round, which lumps the docking that l09_stub1_pten resolves.

Boundaries and what is left out. The proteasomal step itself is not wired
here: polyub_esr1_e2 is a declared, policy-published terminal pool, like
polyub_pten, and whichever module owns receptor proteolysis can draw on
it. Receptor material is conserved up to that point, so nothing vanishes.
ERbeta is supported by the same record and l02_esr2_chaperone holds the
parallel species, but only the ERalpha arm is coded, to keep one change
reviewable; the ERbeta arm is unimplemented, not denied. The axonemal
dynein assembly function and the dynein axonemal particle localisation
(ISS) need a motile cilium and are not modelled. Nothing is inferred
about dyslexia or neuronal migration.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dnaja2 import ligase
from runs.contributions.l02_esr1_chaperone import released
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LigandedReceptorCapture(Component):
    """DNAAF4 holds the estradiol-bound ERalpha monomer, 1:1.

    Only esr1_e2 is bound, which is how the record's estradiol dependence
    is expressed: the unliganded receptor and the chaperone-held forms of
    l02_esr1_chaperone are untouched. A held receptor cannot enter the
    dimerisation step of that module. Rates assumed on the scale of this
    cell's other 1:1 cytosolic contacts; the record gives none.
    """
    factor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=docking * factor * client,
                 per_cycle=[move(1, client, held), spend(1, factor)],
                 publish_extent=True)
    undock = cycle(rate=escape * held,
                   per_cycle=[move(1, held, client), form(1, factor)])


class PresentedReceptorTagging(Component):
    """STUB1 polyubiquitinates the DNAAF4-presented receptor.

    Held counts one DNAAF4 and one liganded receptor; tagged counts one
    receptor and three ubiquitins, matching the l09_stub1_pten accounting
    for its own client. DNAAF4 is returned, the discharged E2 goes back to
    the free pool, and the ligase is read and retained rather than held
    for a round, which absorbs the separate docking step that module
    resolves. Transfer is limited by the first of three E2 discharges,
    the later two pooled as fast, as there.
    """
    held: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * held * ligase * donor,
                per_cycle=[spend(1, held), form(1, tagged), form(1, factor),
                           move(3, donor, spent)],
                publish_extent=True)


factor = cell.stock(cytosol, "available_dnaaf4", U)
held = cell.stock(cytosol, "dnaaf4_esr1_e2", U)
tagged = cell.stock(cytosol, "polyub_esr1_e2", U)
parts: tuple[Component, ...] = (
    LigandedReceptorCapture(factor=factor, client=released,
                            held=held).named("l02b_dnaaf4_esr1_capture"),
    PresentedReceptorTagging(held=held, ligase=ligase, donor=charged, spent=e2,
                             factor=factor, tagged=tagged).named("l02b_dnaaf4_esr1_tagging"),
    # Escape and tagging both spend the held complex; capture and the free
    # loss both spend DNAAF4. One policy each, here with their owner.
    Access(pool=factor).named("l02b_available_dnaaf4_access"),
    Access(pool=held).named("l02b_dnaaf4_esr1_held_access"),
    # Published with the declaration, as polyub_pten is, for whichever
    # module comes to own receptor proteolysis. Users add none of their own.
    Access(pool=tagged).named("l02b_polyub_esr1_access"),
    synthesis(factor, 0 * U / T,
              source="Conditional cytosolic DNAAF4 cohort. Absent by default, so an "
                     "unsupplied run leaves l02_esr1_chaperone and l04_esr1 unchanged."),
    degradation(factor, 0.05 / T,
                source="Borrow the 20 T free lifetime used for other conditional "
                       "cohorts here. Not measured for DNAAF4."),
)
# Free STUB1, charged ubiquitin and free UBE2D keep the policies already
# published for them; esr1_e2 keeps its declaration and starting amount in
# l02_esr1_chaperone, where its one policy is added with this change.
# Vary available_dnaaf4 at fixed estradiol and compare esr1_e2, active
# ESR1 dimers and TFF1 induced RNA, and the STUB1 left to its other clients.
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U, tagged: 0 * U}
