"""Q8N5Z5. PMID 28859855 hepatic PKA-dependent two-site PHLPP2
phosphorylation promotes KCTD17 recruitment in mice. Transfer to
an optional human hepatic cohort. PMID 17386267 supports PHLPP2
specificity for AKT1. As for CPPED1, select only the exposed S473
intermediate before PDPK1. Compare active AKT1 and eIF4B marking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l05_cpped1 import primed, inactive, phosphate_c
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l09_btrc import PerRecognition, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import Assembly, core_c
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhlppReset(Component):
    source = (
        "Borrow CPPED1 1/(U T) hydrolysis, water buffered. Assume "
        "equal activity until captured and retain both PKA marks "
        "on retired client equivalents. No PHLPP2 reset in this pulse."
    )
    zero: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * (zero + one + two) * marked,
                  per_cycle=[move(1, marked, bare), form(1, pi)], publish_extent=True)


adaptor, ligase, zero, one, two, bound, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "kctd17_sets", "crl3_kctd17", "active_phlpp2", "phlpp2_p1", "phlpp2_p2",
        "kctd17_phlpp2_p2", "tagged_phlpp2_p2", "proteasome_phlpp2", "phlpp2_peptide_equivalents",
    )
)
# Two transfers in unresolved order at the MITF 1/(U² T) scale.
# Borrow one paired CUL3 allocation per competent adaptor set and
# BTRC docking and single donor package commitment only after mark two.
parts: tuple[Component, ...] = (
    PhlppReset(zero=zero, one=one, two=two, marked=primed, bare=inactive, pi=phosphate_c),
    *(MitfKinase(enzyme=pka, before=a, after=b, atp=atp_c, adp=adp_c).named(f"phlpp2_mark_{i}")
      for i, (a, b) in enumerate(((zero, one), (one, two)), 1)),
    Assembly(core=core_c, adaptor=adaptor, active=ligase).named("assemble_kctd17"),
    PerRecognition(ligase=ligase, client=two, bound=bound, package=donor, tagged=tagged).named("tag_phlpp2"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_phlpp2"),
    Process(bound=busy, free=free, products=products).named("process_phlpp2"),
    *(Access(pool=s).named("phlpp2_" + key + "_access") for s, key in (
        (ligase, "ligase"), (bound, "bound"), (zero, "zero"), (one, "one"), (two, "two"),
    )),
    synthesis(adaptor, 0 * U / T, source="Conditional hepatic adaptor set pulse."),
    synthesis(zero, 0 * U / T, source="Optional hepatic PHLPP2 pulse."),
    *(degradation(s, 0.1 / T, source="Borrow CPPED1 10 T idle lifetime.")
      for s in (ligase, zero, one, two)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
