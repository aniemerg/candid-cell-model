"""Palmitoylation keeps TBC1D3 off the CUL7 ligase; the bare form is lost.

How the fate of the modified form differs: once the CUL7-FBXW8 ligase has
tagged it, TBC1D3 is committed to proteasomal loss, while the palmitoylated
pool of l11_tbc1d3 keeps its existing fate and is never a client here.
Protection is positional, not a separate rate: only the depalmitoylated
form can dock the ligase, so repalmitoylation and ubiquitination compete for
the same molecule, and the whole loss route switches off when the
palmitoylation cycle favours the membrane form.

Which existing function depends on its availability: the available TBC1D3
pool drives the ARF6-GGA3 docking of l11_tbc1d3 and, through it, the active
Rabex5-Rabaptin5 exchange factor that l11_rab22a uses to load RAB22A with
GTP for sorting-endosome delivery, and the macropinocytic pulse in that same
module. Losing TBC1D3 therefore reaches RAB22A activity and its cargo route
without any new connection being invented for it.

What else sees the change: the ligase and the charged ubiquitin packages are
shared. The assembled CUL7-FBXW8 pool of l06_fbxw8 and the charged ubiquitin
packages of l09_fem1a are now drawn on by two clients, so TBC1D3 turnover
and IRS1 turnover compete for one ligase and one ubiquitin supply. Both
pools already carry their owner's access policy, so the split is published
rather than silent.

Conservation across states: TBC1D3 is conserved until the proteasome. It
moves between the palmitoylated pool, the bare cytosolic pool, the ligase
complex and the tagged pool, and the reversible steps return it; the ligase
is returned by the shared recognition component after each commitment.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * UniProtKB Q8IZP1 (2026_04) PTM, both entries from PMID 23578663:
    TBC1D3 is ubiquitinated by a CUL7-based E3 ligase, which leads to
    proteasomal degradation, and palmitoylation is required for membrane
    localization and protects TBC1D3 from ubiquitination. The ligase
    family, the proteasomal fate and the protective role of palmitoylation
    are MEASURED there; the substrate receptor is read as FBXW8, which is
    the CUL7 receptor this cell already assembles (l06_fbxw8), and that
    identification is BORROWED from the complex rather than from the paper.
  * The protected form is identified with the existing `available_tbc1d3`
    pool because that pool drives membrane events (ARF6-GGA3 docking, the
    macropinocytic pulse) and palmitoylation is what puts TBC1D3 on the
    membrane. The bare cytosolic form is declared here as a separate state
    rather than by reinterpreting the owner's pool.
  * Palmitoylation and depalmitoylation are effective: no ZDHHC enzyme,
    thioesterase or palmitoyl-CoA pool in this cell has an owner, so the
    two rates ABSORB enzyme abundance and acyl-CoA supply and no lipid is
    debited. ASSUMED 0.2/T loss of the acyl group and 0.5/T return, that is
    a membrane-favouring cycle with a 5 T exposed window, which sets how
    much of the pool the ligase can ever see. Both are replaceable the
    moment a palmitoyltransferase gets an owner, and they are the main
    quantitative assumption in this module.
  * Recognition, commitment and the ubiquitin package count are taken
    unchanged from the shared l09_fem1a recognition component, which the
    CUL7-FBXW8 ligase already uses for IRS1: reversible docking, one client
    per assembled ligase unit and one precharged ubiquitin package per
    commitment, at its 1 T encounter and twofold commitment scales. No
    second tagging implementation is introduced.
  * Loss of the tagged form is routed through the shared
    runs.protein_turnover degradation at an ASSUMED 0.5/T, a 2 T dwell from
    tagging to clearance, matching how other tagged clients are cleared
    here. No loss is added to any pool this module does not declare, so
    with the acyl cycle switched off the existing behaviour is unchanged.
  * Copy number: none is supplied with this annotation. The entry notes
    that TBC1D3 is encoded by many near-identical paralogs with variable
    copy number between genomes, so a single abundance would be misleading;
    the amount is unknown, not zero, and this module sets none, taking its
    client from the owner's pool instead.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_fbxw8 import ligase
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l11_tbc1d3 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AcylCycle(Component):
    """The palmitoyl group comes off and goes back on, with no lipid debited.

    Only the bare form is exposed to the ligase, so this cycle sets the
    protected fraction. Both directions are effective rates standing in for
    enzymes this cell has not declared.
    """
    source = __doc__
    membrane: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    strip = parameter(0.2 / T, nonnegative=True)
    attach = parameter(0.5 / T, nonnegative=True)
    expose = cycle(rate=strip * membrane, per_cycle=[move(1, membrane, bare)], publish_extent=True)
    protect = cycle(rate=attach * bare, per_cycle=[move(1, bare, membrane)], publish_extent=True)


bare = cell.stock(cytosol, "depalmitoylated_tbc1d3", U)
complexed = cell.stock(cytosol, "cul7_fbxw8_tbc1d3", U)
tagged = cell.stock(cytosol, "ubiquitinated_tbc1d3", U)
parts: tuple[Component, ...] = (
    AcylCycle(membrane=scaffold, bare=bare).named("l11_tbc1d3_acyl_cycle"),
    Recognition(free=ligase, client=bare, complexed=complexed, donor=donor,
                tagged=tagged).named("l11_cul7_fbxw8_tbc1d3_capture"),
    degradation(tagged, 0.5 / T,
                source="Assumed 2 T dwell from ubiquitination to proteasomal clearance, through "
                       "the shared turnover process. Only the tagged form carries this loss."),
)
# All three states start empty: everything here comes from the palmitoylated
# pool owned by l11_tbc1d3, so the module is silent until that is supplied.
start: dict[Stock, Quantity] = {bare: 0 * U, complexed: 0 * U, tagged: 0 * U}
