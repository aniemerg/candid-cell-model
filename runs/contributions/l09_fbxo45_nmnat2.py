"""A cullin-free MYCBP2-FBXO45-SKP1 ligase removes NMNAT2 and lowers NAD salvage.

CPX-8004 (Complex Portal, ECO:0005547): one MYCBP2 (O75592, also
PAM), one FBXO45 (P0C2W1) and one SKP1 (P63208) form a non-canonical
ligase without CUL1. Its named target is NMNAT2 (Q9BZQ4). PMID
29997255 (human cells and binding assays): FBXO45 is needed to
assemble the PAM/FBXO45/SKP1 complex, SKP1 binds only FBXO45 and
strengthens FBXO45 binding to NMNAT2, and PAM polyubiquitinates NMNAT2
and controls its proteasomal loss. No rate or copy number is
reported.

The cell has NMNAT2 as the Golgi-facing enzyme of l05_nmnat2 and
l10_nmnat2, and nuclear free SKP1 in l09_skp1. FBXO45 and MYCBP2 are
new optional cytosolic pools that start empty with no supply, so the
route is silent by default. Assembly is FBXO45 with SKP1, then
MYCBP2. That order is a bookkeeping choice consistent with the
contacts reported. As in l09_fbxo7, free SKP1 is assumed to exchange
rapidly across the envelope, so the one nuclear pool is used.

Limiting parts. The scarcest of FBXO45, SKP1 and MYCBP2 caps the
ligase. SKP1 held here is taken from SCF cores, FBXO7 and the PRC1.1
bridges. The assembled ligase holds one NMNAT2 at a time, passes one
precharged package with chain length pooled, and is released whole.
Tagged NMNAT2 competes for shared proteasome slots. The product
followed is NAD made by NMNAT2: its salvage and NaAD extents fall as
active NMNAT2 falls, and NMN is left for NMNAT3 and nuclear transfer.
The first-order NMNAT2 loss in l05_nmnat2 stays as the part that
does not depend on this ligase.

Compare NMNAT2 salvage extent and cytosolic NAD at equal NMN across
FBXO45 and MYCBP2 pulses, with and without a SKP1 pulse. Hepatocyte
SKP1 half-lives of 42.9 and 41.0 h (PMID 29449567, total protein) are
not mapped to T and add no loss. Implemented without execution.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_nmnat2 import active as nmnat2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_skp1 import adaptor as skp1
from runs.contributions.l09_turnover import Access, Process, free as slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CullinFreeAssembly(Component):
    source = (
        "CPX-8004 stoichiometry, PMID 29997255. Assumed, replaceable "
        "values on the scale of the other SKP1 contacts: each "
        "pairing at 1/(U T) with 2 T residence. Only the free "
        "FBXO45:SKP1 module parts, and a ligase holding NMNAT2 "
        "cannot come apart. Both pairings sit in one component, so "
        "the module needs no separate sharing policy."
    )
    fbox: Stock = reads_amount(U)
    skp1: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(0.5 / T, nonnegative=True)
    join_module = cycle(rate=pairing * fbox * skp1,
                        per_cycle=[move(1, fbox, module), spend(1, skp1)])
    part_module = cycle(rate=parting * module,
                        per_cycle=[move(1, module, fbox), form(1, skp1)])
    join_ring = cycle(rate=pairing * module * ring,
                      per_cycle=[move(1, module, ligase), spend(1, ring)], publish_extent=True)
    part_ring = cycle(rate=parting * ligase,
                      per_cycle=[move(1, ligase, module), form(1, ring)])


class PamRecognition(Recognition):
    source = (
        "PMID 29997255. Borrow the l09_fem1a recognition values: "
        "1 T encounter at unit ligase, 2 T escape, and one "
        "precharged package at 1/(U T) with the ligase released. "
        "Assumed. Chain length and the MYCBP2 relay chemistry are "
        "pooled in the one transfer."
    )


fbxo45, mycbp2, module, ligase, held, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_fbxo45", "available_mycbp2", "skp1_fbxo45", "mycbp2_fbxo45_skp1",
        "mycbp2_fbxo45_skp1_nmnat2", "tagged_nmnat2", "proteasome_nmnat2",
        "nmnat2_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    CullinFreeAssembly(fbox=fbxo45, skp1=skp1, module=module, ring=mycbp2,
                       ligase=ligase).named("l09b_mycbp2_fbxo45_skp1_assembly"),
    PamRecognition(free=ligase, client=nmnat2, complexed=held, donor=donor,
                   tagged=tagged).named("l09b_mycbp2_nmnat2"),
    Delivery(extracted=tagged, available=slots, occupied=busy).named("l09b_deliver_nmnat2"),
    Process(bound=busy, free=slots, products=products).named("l09b_process_nmnat2"),
    *(Access(pool=s).named("l09b_" + key + "_access")
      for s, key in ((fbxo45, "available_fbxo45"), (mycbp2, "available_mycbp2"),
                     (ligase, "mycbp2_fbxo45_skp1"))),
    *(part for s, label in ((fbxo45, "FBXO45"), (mycbp2, "MYCBP2")) for part in (
        synthesis(s, 0 * U / T, source="Optional cytosolic " + label + " input. No Translation makes it yet."),
        degradation(s, 0.1 / T, source="Assume a 10 T free lifetime, protected while assembled."),
    )),
)
# Module counts one FBXO45 and one SKP1. Ligase adds one MYCBP2. Held adds
# one NMNAT2. Tagged and proteasome-bound count one NMNAT2 and one package.
# Active NMNAT2 gains a second draw here, so its one policy is published
# with its declaration in l05_nmnat2. SKP1, packages and slots keep theirs.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
