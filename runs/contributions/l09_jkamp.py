"""Q9P055. PMID 18784250 ER-associated proteasome recruitment.
PMID 19269966 RNF5 and Ubc13 modification reduces JAMP association
with Rpt5 without destroying JAMP. Reserve one free proteasome per
contact. Transfer an extracted client into the existing ERAD queue,
releasing the scaffold. Compare ACTB access and ERAD processing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_erad import extracted, occupied
from runs.contributions.l09_turnover import Access, free
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l09_ube2v1 import charged as extender, idle
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ErDock(InhibitorBinding):
    source = "Assume 1/(U T) local recruitment and 2 T residence like VCP adaptor capture."


class ErSorting(Component):
    source = (
        "Use UBE2D as a replaceable primer then UBE2N-V1 for a "
        "single K63 extension. Assume unavailable from first transfer "
        "until the end of the pulse, with both tags retained. Borrow "
        "SPOP 1/(U² T) transfer per step. Use twice the soluble ERAD "
        "encounter rate for an ER-localized proteasome."
    )
    ligase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=transfer * ligase * site * primer,
                  per_cycle=[move(1, site, mono), move(1, primer, e2)])
    extend = cycle(rate=transfer * ligase * mono * extender,
                   per_cycle=[move(1, mono, modified), move(1, extender, idle)])
    load = cycle(rate=capture * docked * client,
                 per_cycle=[move(1, client, busy), move(1, docked, site)], publish_extent=True)


site, docked, mono, modified, ligase = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_jkamp", "jkamp_proteasome", "jkamp_mono_ub", "jkamp_k63_diub", "er_active_rnf5",
    )
)
parts: tuple[Component, ...] = (
    ErDock(inhibitor=site, partner=free, bound=docked).named("jkamp_docking"),
    ErSorting(ligase=ligase, site=site, primer=charged, e2=e2, mono=mono, extender=extender,
              idle=idle, modified=modified, docked=docked, client=extracted, busy=occupied).named("jkamp_sort"),
    Access(pool=site).named("jkamp_access"),
    Access(pool=docked).named("jkamp_proteasome_access"),
    Access(pool=extracted).named("extracted_erad_access"),
    synthesis(ligase, 0 * U / T, source="Optional active RNF5 pulse."),
    degradation(ligase, 0.1 / T, source="Borrow ER HRD1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
