"""Replace effective protein arrival with a message and a shared ribosome cohort.

To resolve another gene, add its uppercase symbol to DETAILED before the
shared cell imports its contributions. Use a fresh construction for a new
selection. Only the chosen birth route enters parts. The existing loss,
protein starts, sharing rules and catalytic reactions stay with their owners.

Genes with no background supply always have the explicit machinery. By
default their message, engaged ribosomes and intermediates start empty.
A finite input can use the contribution's expression_birth.message in
Run.changing or expression_birth.entry.rate in Run.with_parameters. A second
gene in the same module has expression_birth_<gene> in lowercase. The
entry rate is in U/T. For a gene in transcript_parameters.LOCI this
parameter controls Pol II recruitment before processing and export.
Otherwise it supplies mature cytosolic message directly.

For a hepatocyte RNA scenario, add symbols to HEPATOCYTE before construction.
Use HEPATOCYTE = frozenset(HEPATOCYTE_RNA) to select all listed genes. This
selection takes precedence over DETAILED, replacing nominal message targets
only for the selected genes. A pre-existing message starts at the target.
A new-message cohort starts empty and approaches the same target through
arrival and decay. Missing and undetected inputs both give zero RNA in this
scenario, with the distinction preserved in expression_hepatocytes.

Choose a few positive sources at a time. The old effective supplies did
not compete for the small tracked ribosome pool. Turning them all into
explicit demand at once changes the scale of this illustrative cell.
"""
from dataclasses import dataclass

from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.elongation_costs import translating
from runs.elongation_parameters import completion
from runs.expression_hepatocytes import HEPATOCYTE_RNA
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


DETAILED = frozenset({"GMPS"})  # Selected positive sources. Conditional cohorts need no entry here.
HEPATOCYTE = frozenset()  # Optional HPA-based expression, one or more listed genes.
# Human UniProtKB 2026_04 transit-peptide annotation and mitochondrial location
# support precursor processing. TOM, TIM23-PAM and MPP use for each cargo are
# assumptions based on the general matrix route R-HSA-1299478. The existing
# matrix_delivery owns the ATP, channel, HSPA9, MPP and leader accounting.
MATRIX_PRESEQUENCES = frozenset({
    'AARS2', 'ACAA2', 'ACADSB', 'ACSF2', 'ACSF3', 'ACSM1', 'ACSM3', 'ACSM4', 'ACSM6', 'ACSS3',
    'ALDH1B1', 'ALDH6A1', 'AMT', 'ARG2', 'AUH', 'CARS2', 'CLYBL', 'CSKMT', 'DGUOK', 'ECI1',
    'FAHD2A', 'FAHD2B', 'FASTKD1', 'GFM1', 'HIBADH', 'HIBCH', 'HINT2', 'HTD2', 'IARS2', 'LARS2',
    'LIPT1', 'LIPT2', 'MCAT', 'MRM1', 'MRM3', 'MTFMT', 'MTIF3', 'MTRF1', 'NADK2', 'NAGS',
    'OSGEPL1', 'PARS2', 'PCK2', 'PPA2', 'PPM1K', 'PPTC7', 'PRORP', 'SARDH', 'SDHAF4', 'TK2',
    'VARS2', 'WARS2',
    'DECR1', 'ECHS1', 'GLDC', 'HARS2', 'IVD', 'NARS2', 'TRMT10C', 'YARS2',
})
# Selected human cargo-receptor pairs only. These shared carriers start
# empty. A chain awaits available carrier and nuclear Ran-GTP for delivery.
NUCLEAR_CARRIERS = {'GNL2': 'KPNB1', 'RBM4': 'TNPO3'}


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


def message_path(gene: str, key: str, message: Stock, inactive: Stock, target: Quantity,
                 start: dict[Stock, Quantity]) -> tuple[Component, Component]:
    """Select one RNA source and match its nominal drive to the message hazard."""
    from runs.transcript_parameters import LOCI, RNA_LOSS

    loss = RNA_LOSS.get(gene, 0.25) / T
    if gene in LOCI:
        from runs.transcript_production import locus
        entry = locus(gene, key, message, loss * target, LOCI[gene], start)
    else:
        entry = MessageArrival(message=message, rate=loss * target).named(key + "entry")
    from runs.decapping_targets import TARGETS
    if gene in TARGETS:
        from runs.message_clearance import clearance
        return entry, clearance(gene, key, message, inactive, loss, TARGETS[gene], start)
    decay = tr.MessageDecay(
        message=message, inactive=inactive, shortening=loss,
    ).named(key + "decay")
    return entry, decay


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
    entry: Component | None = None
    translation: tr.Translation | None = None


def receptor_delivery(receptor: str, key: str, cargo: Stock, product: Stock):
    """Reserve one shared receptor through reversible capture and nuclear entry."""
    from runs.contributions.l05_xpot import ran_gtp
    from runs.contributions.l06_rpl18a import DirectRibosomalImport
    from runs.contributions.l09_turnover import Access

    class CargoImport(DirectRibosomalImport):
        source = (
            "Borrow the RPL18A encounter, release and Ran-dependent transit "
            "scales. Use one shared receptor per accessible chain, including "
            "any adaptor dependence in its effective encounter rate."
        )

    loaded = cell.stock(cytosol, key + receptor.lower() + "_bound", U)
    start = {loaded: 0 * U}
    parts: list[Component] = [Access(pool=loaded).named(key + "release_access")]
    if receptor == "KPNB1":
        from runs.contributions.l06_parp16 import target as carrier
        from runs.contributions.l08_kpna1 import complexed as returning

        # Use the shared KPNB1-Ran endpoint. Receptor recycling lies beyond
        # that same boundary for RPL18A and the other KPNB1 cargoes.
    elif receptor == "TNPO3":
        from runs.contributions.l04_rbm20_import import carrier
        from runs.contributions.l05_ipo9 import Ipo9Return, x
        from runs.nuclear_inventory import nucleus

        # UniProt Q9BWF3 describes loss of RBM4 binding upon Ran-GTP
        # contact. Borrow IPO9 recycling after release. Return one receptor,
        # Ran-GDP and phosphate per hydrolysis without duplicating this
        # carrier's existing free stock or allocation policy.
        returning = cell.stock(nucleus, "tnpo3_ran_gtp", U)
        start[returning] = 0 * U
        parts.append(Ipo9Return(returning=returning, carrier=carrier, gap=x.gap,
                                gdp=x.ran_gdp, pi=x.phosphate_c).named(key + "carrier_return"))
    else:
        raise ValueError("Unsupported nuclear receptor")
    parts.append(CargoImport(cargo=cargo, carrier=carrier, bound=loaded, ran=ran_gtp,
                             returning=returning, delivered=product).named(key + "entry_cargo"))
    return tuple(parts), start


def supply(gene: str, protein: Stock, nominal: Quantity, *, source: str, route: str,
           existing_message: bool) -> Birth:
    """Resolve a single chain equivalent at a time. Keep the reference supply for comparison."""
    if nominal.value and gene not in DETAILED and gene not in HEPATOCYTE:
        return Birth((synthesis(protein, nominal, source=source),), {})

    key = gene.lower() + "_expression_"
    message = cell.stock(cytosol, key + "mrna", U)
    inactive = cell.stock(cytosol, key + "inactive_mrna", U)
    engaged = cell.stock(cytosol, key + "ribosomes", U)
    # At 1 U free ribosomes and unit loading per U per T, nominal * T
    # message would request nominal U/T of initiations before allocation.
    # Match the reference shortening hazard of tr.MessageDecay at that pool.
    # No pre-engaged ribosomes are added. Completion and any transit lag
    # remain visible even when the initial message is already present.
    target = nominal * T
    if gene in HEPATOCYTE:
        # Human Protein Atlas hepatocyte RNA, nCPM. Assume 1 U of message
        # per million nCPM. Keep the whole-transcriptome denominator even
        # for a subset. The selected loss sets nominal replacement.
        _, ncpm = HEPATOCYTE_RNA[gene]
        target = (0 if ncpm is None else ncpm) * U / 1_000_000
    start = {message: target if existing_message else 0 * U,
             inactive: 0 * U, engaged: 0 * U}
    entry, decay = message_path(gene, key, message, inactive, target, start)
    steps: list[Component] = []
    product = protein
    if route != "rapid":
        product = cell.stock(cytosol, key + "new_chain", U)
        start[product] = 0 * U
        last = product
        presequence = route in ("matrix", "matrix_folding") and gene in MATRIX_PRESEQUENCES
        if presequence:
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
        if route in ("nuclear", "nuclear_folding") and gene in NUCLEAR_CARRIERS:
            transport, transit = receptor_delivery(NUCLEAR_CARRIERS[gene], key, last, protein)
            steps.extend(transport)
            start.update(transit)
        elif not presequence:
            final = {"matrix": "matrix_delivery", "nuclear": "nuclear_delivery",
                     "folding": "fold", "matrix_folding": "mature",
                     "nuclear_folding": "nuclear_entry"}[route]
            steps.append(Delivery(incoming=last, ready=protein).named(key + final))
    translated = translating(
        gene,
        message=message, free=tr.free, engaged=engaged, product=product,
        turnover=completion(gene),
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
    if nominal.value and gene not in DETAILED and gene not in HEPATOCYTE:
        return Birth(tuple(parts), {})
    birth = supply(gene, protein, nominal, source=original.source, route=route,
                   existing_message=existing_message)
    selected = tuple(component for p in parts
                     for component in (birth.parts if p is original else (p,)))
    return Birth(selected, birth.start, birth.message, birth.entry, birth.translation)
