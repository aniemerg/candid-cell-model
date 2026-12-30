"""Replace effective protein arrival with a message and a shared ribosome cohort.

To resolve another gene, add its uppercase symbol to DETAILED before the
shared cell imports its contributions. Use a fresh construction for a new
selection. Only the chosen birth route enters parts. The existing loss,
protein starts, sharing rules and catalytic reactions stay with their owners.

Genes with no background supply always have the explicit machinery. Their
message, engaged ribosomes and newly translated intermediates start empty.
A finite input can use the contribution's expression_birth.message in
Run.changing or expression_birth.entry.rate in Run.with_parameters. A second
gene in the same module has expression_birth_<gene> in lowercase. The
entry rate is mature message arrival in U/T.

Choose a few positive sources at a time. The old effective supplies did
not compete for the small tracked ribosome pool. Turning them all into
explicit demand at once changes the scale of this illustrative cell.
"""
from dataclasses import dataclass

from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


DETAILED = frozenset({"GMPS"})  # Selected positive sources. Conditional cohorts need no entry here.
# Human UniProtKB 2026_04 transit-peptide annotation and mitochondrial location
# support precursor processing. TOM, TIM23-PAM and MPP use for each cargo are
# assumptions based on the general matrix route R-HSA-1299478. The existing
# matrix_delivery owns the ATP, channel, HSPA9, MPP and leader accounting.
MATRIX_PRESEQUENCES = frozenset({
    'ACSM1', 'ACSM6', 'CSKMT', 'FAHD2A', 'LIPT2', 'MRM1', 'MRM3', 'MTIF3', 'MTRF1', 'NADK2',
    'PPTC7', 'PRORP',
})


class MessageArrival(Component):
    source = (
        "Assumed effective arrival of mature cytosolic mRNA. Transcription, "
        "processing, export and nucleotide supply lie outside this boundary. "
        "No promoter response or absolute cellular time is inferred."
    )
    message: Stock = reads_amount(U)
    rate = parameter(0 * U / T, nonnegative=True)
    deliver = flow(source=external("exported_transcripts"), target=message,
                   rate=rate, publish_total=True)


class Delivery(Component):
    source = (
        "Transfer one chain per step, retaining its identity during delivery. "
        "Borrow the illustrative 1/T completion scale of translation.Translation "
        "for each finite wait. Transport machinery, energy and cofactors are "
        "implicit. No retirement before the existing destination is assumed."
    )
    incoming: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    speed = parameter(1 / T, nonnegative=True)
    transfer = flow(source=incoming, target=ready, rate=speed * incoming, publish_total=True)


@dataclass(frozen=True)
class Birth:
    parts: tuple[Component, ...]
    start: dict[Stock, Quantity]
    message: Stock | None = None
    entry: MessageArrival | None = None
    translation: tr.Translation | None = None


def supply(gene: str, protein: Stock, nominal: Quantity, *, source: str, route: str,
           existing_message: bool) -> Birth:
    """Resolve a single chain equivalent at a time. Keep the reference supply for comparison."""
    if nominal.value and gene not in DETAILED:
        return Birth((synthesis(protein, nominal, source=source),), {})

    key = gene.lower() + "_expression_"
    message = cell.stock(cytosol, key + "mrna", U)
    inactive = cell.stock(cytosol, key + "inactive_mrna", U)
    engaged = cell.stock(cytosol, key + "ribosomes", U)
    # At 1 U free ribosomes and unit loading per U per T, nominal * T
    # message would request nominal U/T of initiations before allocation.
    # Match the 0.25/T shortening hazard of tr.MessageDecay at that pool.
    # No pre-engaged ribosomes are added. Completion and any transit lag
    # remain visible even when the initial message is already present.
    entry = MessageArrival(message=message, rate=0.25 * nominal).named(key + "entry")
    decay = tr.MessageDecay(message=message, inactive=inactive).named(key + "decay")
    start = {message: nominal * T if existing_message else 0 * U,
             inactive: 0 * U, engaged: 0 * U}
    steps: list[Component] = []
    product = protein
    if route != "rapid":
        product = cell.stock(cytosol, key + "new_chain", U)
        start[product] = 0 * U
        last = product
        if route in ("matrix", "matrix_folding") and gene in MATRIX_PRESEQUENCES:
            from runs.contributions.l03_tfam_import import matrix_delivery

            # Return a processed chain once per passage. Reserve a separate
            # maturation step only for a route that requested it.
            destination = protein
            if route == "matrix_folding":
                destination = cell.stock(matrix, key + "imported", U)
                start[destination] = 0 * U
            transport, transit = matrix_delivery(key + "cargo", product, destination)
            steps.extend(transport)
            start.update(transit)
            if route == "matrix_folding":
                steps.append(Delivery(incoming=destination, ready=protein).named(key + "mature"))
        elif route in ("matrix_folding", "nuclear_folding"):
            # Nuclear cargo folds before entry. Matrix cargo enters before maturation.
            to_matrix = route == "matrix_folding"
            middle = cell.stock(matrix if to_matrix else cytosol,
                                key + ("imported" if to_matrix else "folded"), U)
            start[middle] = 0 * U
            steps.append(Delivery(incoming=product, ready=middle).named(
                key + ("import" if to_matrix else "fold")
            ))
            last = middle
        if route not in ("matrix", "matrix_folding") or gene not in MATRIX_PRESEQUENCES:
            final = {"matrix": "matrix_delivery", "nuclear": "nuclear_delivery",
                     "folding": "fold", "matrix_folding": "mature",
                     "nuclear_folding": "nuclear_entry"}[route]
            steps.append(Delivery(incoming=last, ready=protein).named(key + final))
    translated = tr.Translation(
        message=message, free=tr.free, engaged=engaged, product=product,
    ).named(key + "translate")
    return Birth((entry, decay, translated, *steps), start, message, entry, translated)


def replace_supply(parts: tuple[Component, ...], gene: str, protein: Stock, *,
                   route: str, existing_message: bool) -> Birth:
    """Select one source from a module that also supplies other proteins.

    Several owners build their sources in a loop or derive them from measured
    loss and assembly stoichiometry. Read the original per-instance rate in U/T
    so those estimates stay in one place. In detailed mode the old component
    leaves the tuple entirely. All losses and other components keep their order.
    """
    from runs.protein_turnover import Synthesis

    original, = (p for p in parts if isinstance(p, Synthesis) and p.protein.key == protein.key)
    nominal = original.rate.value
    if nominal.value and gene not in DETAILED:
        return Birth(tuple(parts), {})
    birth = supply(gene, protein, nominal, source=original.source, route=route,
                   existing_message=existing_message)
    selected = tuple(component for p in parts
                     for component in (birth.parts if p is original else (p,)))
    return Birth(selected, birth.start, birth.message, birth.entry, birth.translation)
