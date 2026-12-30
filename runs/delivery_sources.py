"""Deliver an individual expressed chain to an existing functional pool.

Use the selectors in runs.expression_sources before constructing a fresh
cell. DETAILED keeps the nominal message scale of the original input.
HEPATOCYTE instead uses the supplied Human Protein Atlas hepatocyte RNA
weight in nCPM. Assume one U of available messages per million nCPM.
This is a transcriptome-wide denominator even for a single selected gene.
Positive supplies are unchanged unless selected. An optional zero supply
always has an explicit message cohort, initially empty without an RNA input.

The existing message_path determines the mature RNA source and loss. One
initiation borrows one shared ribosome. Completion returns that ribosome
and supplies one chain. The illustrative mean translation time in T is the
reviewed human chain length divided by 400 residues, following the existing
processing clients. No measured translation speed or ribosome density is
implied. An effective folding or transport delay uses the 1/T Delivery rate.
Where a reviewed transit peptide supports a precursor, use the shared
matrix import path with its own ATP, pore, chaperone and leader accounting.
The assignments of those carriers to individual proteins are assumptions.

A lifetime-adjusted owner passes its early arrival stock after renewal.
That keeps the owner's early attrition, stabilization and original mature
loss logic in charge. All other owners pass their normal receiving stock.
Only the matching synthesis is replaced. Other processes, mature starts,
shared-stock policies and the original degradation owners stay in place.
"""
from cellmodel import T, U
from runs import expression_sources as sources
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import Synthesis


def replace_supply(parts, gene, protein, *, location, route, resident, residues,
                   ncpm, precursor=False):
    """Select exactly one original source, including in grouped protein owners."""
    original, = (p for p in parts
                 if isinstance(p, Synthesis) and p.protein.key == protein.key)
    nominal = original.rate.value
    selected = gene in sources.HEPATOCYTE
    if nominal.value and gene not in sources.DETAILED and not selected:
        return sources.Birth(tuple(parts), {})

    key = gene.lower() + "_expression_"
    message = cell.stock(cytosol, key + "mrna", U)
    inactive = cell.stock(cytosol, key + "inactive_mrna", U)
    engaged = cell.stock(cytosol, key + "ribosomes", U)
    # With unit loading and 1 U free ribosomes, target/T is the nominal
    # initiation flux before competition. Never preload engaged ribosomes.
    target = ncpm * U / 1_000_000 if selected else nominal * T
    start = {message: target if resident else 0 * U, inactive: 0 * U, engaged: 0 * U}
    entry, decay = sources.message_path(gene, key, message, inactive, target, start)

    steps = []
    product = protein
    if route != "direct":
        product = cell.stock(cytosol, key + "new_chain", U)
        start[product] = 0 * U
        waiting = product
        if route == "fold_entry":
            folded = cell.stock(cytosol, key + "folded", U)
            start[folded] = 0 * U
            steps.append(sources.Delivery(incoming=waiting, ready=folded).named(key + "fold"))
            waiting = folded
        destination = protein
        if route == "entry_mature":
            destination = cell.stock(matrix, key + "imported", U)
            start[destination] = 0 * U
        if precursor:
            from runs.contributions.l03_tfam_import import matrix_delivery

            carriers, transit = matrix_delivery(key + "cargo", waiting, destination)
            steps.extend(carriers)
            start.update(transit)
        else:
            label = "fold" if route == "fold" else location + "_entry"
            steps.append(sources.Delivery(incoming=waiting, ready=destination).named(key + label))
        if route == "entry_mature":
            steps.append(sources.Delivery(incoming=destination, ready=protein).named(key + "mature"))

    translated = tr.Translation(
        message=message, free=tr.free, engaged=engaged, product=product,
        turnover=(400 / residues) / T,
    ).named(key + "translate")
    replacement = (entry, decay, translated, *steps)
    resolved = tuple(item for p in parts for item in (replacement if p is original else (p,)))
    return sources.Birth(resolved, start, message, entry, translated)
