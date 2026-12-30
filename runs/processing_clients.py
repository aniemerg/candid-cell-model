"""Translation, N-terminal processing and ER donor use by identified human clients.

One message can recruit several ribosomes. Each cohort follows a single new
polypeptide through completion. Neither ribosome occupancy nor substrate
delivery implies functional activation at the ultimate destination.

Clock and amount scales are illustrative. U counts particles or chains, T is
a model time. Rate inputs and the presence of an initial message cohort are
independent. Conditional entries can receive a message supply later.

Human Protein Atlas, Single Cell Type Resource, hepatocyte expression,
https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip
(10 November 2026 bundle, CC BY 4.0). Use exact, unique gene names.
Each client's nCPM is a relative RNA abundance in that cell type. Assume
one million normalized counts correspond to 1 U of competent mRNA. Match
its nominal drive to its inactivation hazard (default 0.25/T). A zero or an absent match
leaves the illustrative input empty. Neither implies a biological absence.
For a length-dependent delay assume a 400-residue chain takes 1 T.

NatA and NatB substrate classes follow Van Damme, Int J Mol Sci 2021,
PMID 34639033, Table S1 (CC BY 4.0), or curated UniProtKB annotations.
Reported N-terminal control fractions are comparison values, not fitted
probabilities. ER site evidence uses UniProtKB and published observations
in Cherepanova et al., J Cell Biol 2019, PMID 31296534, Table S1. Use
only a representative glycan. No individual timing or processing order
is inferred from the total number of sites. The enzymatic choices in each
contribution are replaceable assumptions.
"""

from dataclasses import dataclass

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions import translation as tr
from runs.elongation_costs import translating
from runs.contributions.l01_naa80 import coa, donor as acetyl_coa
from runs.contributions.l02_ost import carrier, donor as llo, ost as ost_b
from runs.contributions.l05_nata import ModifiedCompletion
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active as spc
from runs.contributions.l06_mogs import FirstGlucoseRemoval, active as mogs
from runs.contributions.l06_osta import active as ost_a
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_adpgk import glucose as luminal_glucose
from runs.expression_inventory import cytosol
from runs.expression_sources import message_path
from runs.nuclear_inventory import cell
from runs.protein_lifetimes import lifetime
from runs.protein_turnover import degradation


@dataclass(frozen=True)
class Client:
    parts: tuple[Component, ...]
    start: dict[Stock, Quantity]
    message: Stock
    entry: Component
    translator: tr.Translation
    plain: Stock
    processed: Stock


class AcetylEncounter(Component):
    """Rapid-equilibrium donor occupancy and a brief encounter with NatA or NatB."""

    source = (
        "Assume a single available N-terminus on each eligible ribosome. "
        "The rapid encounter limit ignores stable sequestration of the enzyme. "
        "Acetyl-CoA is converted to CoA once, before release of the ribosome."
    )
    enzyme: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    transfer = cycle(
        rate=encounter * enzyme * engaged * donor / (half + donor),
        per_cycle=[move(1, engaged, marked), move(1, donor, spent)],
        publish_extent=True,
    )


class HoldClient(Component):
    """One free catalyst plus one substrate, no donor spent at binding."""

    source = (
        "Assume reversible capture. In a nascent complex the substrate includes "
        "a ribosome. In an ER complex translation has already completed."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * enzyme * client,
        per_cycle=[spend(1, enzyme), spend(1, client), form(1, occupied)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * occupied,
        per_cycle=[spend(1, occupied), form(1, enzyme), form(1, client)],
        publish_extent=True,
    )


class AcetylTransfer(Component):
    source = (
        "Assume donor saturation of a transient enzyme-ribosome complex. "
        "Return the enzyme to its free pool while retaining one engaged "
        "ribosome carrying the acetyl group until modified completion."
    )
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    transfer = cycle(
        rate=turnover * occupied * donor / (half + donor),
        per_cycle=[spend(1, occupied), form(1, enzyme), form(1, marked),
                   move(1, donor, spent)],
        publish_extent=True,
    )


class OSTTransfer(Component):
    source = (
        "RHEA:22980. Count one Glc3Man9GlcNAc2 transfer per selected site. "
        "Assume dilute donor dependence. Return OST and Dol-PP explicitly. "
        "The glycan-bearing chain has no second access to this transfer."
    )
    ost: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    dol_pp: Stock = reads_amount(U)
    glycoprotein: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(
        rate=activity * occupied * donor,
        per_cycle=[spend(1, occupied), form(1, ost), form(1, glycoprotein),
                   move(1, donor, dol_pp)],
        publish_extent=True,
    )


class LeaveWindow(Component):
    source = "First-order end of access for one site while its chain is unbound."
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    hazard = parameter(1 / T, nonnegative=True)
    leave = flow(source=before, target=after, rate=hazard * before, publish_total=True)


def translated_product(prefix: str, basal: Quantity, preexisting: bool, speed: Quantity,
                       product: Stock) -> tuple[Component, Component, tr.Translation, dict]:
    """Make one protein by competition for the common cytosolic ribosomes."""
    message = cell.stock(cytosol, prefix + "mrna", U)
    inactive = cell.stock(cytosol, prefix + "inactive_mrna", U)
    engaged = cell.stock(cytosol, prefix + "engaged_ribosomes", U)
    start = {message: basal if preexisting else 0 * U, inactive: 0 * U, engaged: 0 * U}
    gene = prefix.split("_", 1)[0].upper()
    entry, decay = message_path(gene, prefix, message, inactive, basal, start)
    translation = translating(
        gene,
        message=message, free=tr.free, engaged=engaged, product=product, turnover=speed,
    ).named(prefix + "translate")
    return entry, decay, translation, start


def _bind(prefix: str, enzyme: Stock, substrate: Stock, bound: Stock,
          capture: Quantity, release: Quantity) -> tuple[Component, ...]:
    return (
        HoldClient(enzyme=enzyme, client=substrate, occupied=bound,
                   association=capture, dissociation=release).named(prefix + "binding"),
        Access(pool=bound).named(prefix + "bound_access"),
        Access(pool=substrate).named(prefix + "substrate_access"),
    )


def nascent_acetylation(gene: str, enzyme: Stock, *, baseline: Quantity, existing: bool,
                       completion: Quantity, encounter: Quantity, half: Quantity,
                       off: Quantity, turnover: Quantity, loss: Quantity) -> Client:
    """Track plain completion competing with a single N-terminal transfer.

    For NatA substrates initiator removal is absorbed into eligibility. NatB
    substrates retain the initiator. The two products keep separate turnover
    records with the same hazard. If a protein has a two-state lifetime,
    both products face the same independent early losses before becoming
    available to their downstream partners. Neither form is privileged.
    """
    prefix = gene.lower() + "_nta_"
    plain = cell.stock(cytosol, prefix + "unmodified", U)
    acetylated = cell.stock(cytosol, prefix + "acetylated", U)
    marked = cell.stock(cytosol, prefix + "modified_ribosomes", U)
    bare = lifetime(gene, plain)
    modified = lifetime(gene, acetylated)
    entry, decay, trn, start = translated_product(prefix, baseline, existing, completion, bare.arrival)
    start.update({plain: 0 * U, acetylated: 0 * U, marked: 0 * U})
    engaged = trn.engaged
    parts = [entry, decay, trn]
    if turnover.value:
        bound = cell.stock(cytosol, prefix + "enzyme_ribosomes", U)
        start[bound] = 0 * U
        parts.extend(_bind(prefix, enzyme, engaged, bound, encounter, off))
        parts.append(AcetylTransfer(
            enzyme=enzyme, occupied=bound, donor=acetyl_coa, spent=coa, marked=marked,
            half=half, turnover=turnover,
        ).named(prefix + "transfer"))
    else:
        parts.append(Access(pool=engaged).named(prefix + "engaged_access"))
        parts.append(AcetylEncounter(
            enzyme=enzyme, engaged=engaged, donor=acetyl_coa, spent=coa, marked=marked,
            half=half, encounter=encounter,
        ).named(prefix + "transfer"))
    parts.append(ModifiedCompletion(
        modified=marked, free=tr.free, product=modified.arrival, turnover=completion,
    ).named(prefix + "finish"))
    for cohort in (bare, modified):
        start.update(cohort.start)
        parts.extend(cohort.acquisition)
        parts.append(cohort.retire(loss, source="Assume equal retirement of both forms."))
    return Client(tuple(parts), start, trn.message, entry, trn, plain, acetylated)


def er_glycosylation(gene: str, *, cleavable: bool, baseline: Quantity, completion: Quantity,
                     capture: Quantity, release: Quantity, transition: Quantity,
                     escape: Quantity, transfer: Quantity) -> Client:
    """Follow one reported site on a new chain through the ER.

    Early capture uses available OST-A. Escape makes the site available
    to OST-B. Only late access is provided when transition is zero.
    The shared model places ER boundary stocks under the cytosol subject.
    Signal release, if present, precedes the modeled site. Timing relative
    to elongation is lumped at completion and is not a translocation model.
    """
    prefix = "er_" + gene.lower() + "_site_"
    arriving = cell.stock(cytosol, prefix + "new", U)
    glycan = cell.stock(cytosol, prefix + "glc3", U)
    processed = cell.stock(cytosol, prefix + "glc2", U)
    plain = cell.stock(cytosol, prefix + "skipped", U)
    entry, decay, trn, start = translated_product(gene.lower() + "_er_", baseline, True,
                                        completion, arriving)
    start.update({s: 0 * U for s in (arriving, glycan, processed, plain)})
    parts = [entry, decay, trn]
    eligible = arriving
    if cleavable:
        eligible = cell.stock(cytosol, prefix + "cleaved", U)
        signal = cell.stock(cytosol, prefix + "signal", U)
        start.update({eligible: 0 * U, signal: 0 * U})
        parts.append(CadherinSignalRemoval(
            chain=arriving, product=eligible, enzyme=spc, signal=signal,
        ).named(prefix + "cleavage"))
        parts.append(degradation(signal, 1 / T, source="Assume rapid signal peptide clearance."))
    windows = []
    if transition.value:
        late = cell.stock(cytosol, prefix + "late", U)
        start[late] = 0 * U
        windows.append(("early_", ost_a, eligible, late, transition))
    else:
        late = eligible
    windows.append(("late_", ost_b, late, plain, escape))
    for label, enzyme, client, leave, rate in windows:
        name = prefix + label
        bound = cell.stock(cytosol, name + "bound", U)
        start[bound] = 0 * U
        parts.extend(_bind(name, enzyme, client, bound, capture, release))
        parts.append(OSTTransfer(
            ost=enzyme, occupied=bound, donor=llo, dol_pp=carrier,
            glycoprotein=glycan, activity=transfer,
        ).named(name + "transfer"))
        parts.append(LeaveWindow(before=client, after=leave, hazard=rate).named(name + "escape"))
    parts.append(FirstGlucoseRemoval(
        enzyme=mogs, initial=glycan, trimmed=processed, sugar=luminal_glucose,
    ).named(prefix + "glucose_removal"))
    for protein in (processed, plain):
        parts.append(degradation(
            protein, 0.05 / T, source="Assume 20 T mean residence before exit from tracked forms.",
        ))
    return Client(tuple(parts), start, trn.message, entry, trn, plain, processed)
