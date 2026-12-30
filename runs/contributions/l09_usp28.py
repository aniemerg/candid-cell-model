"""R-HSA-5696914. PMID 17873522 supports nucleoplasmic FBXW7
recruitment of USP28. Select an accessible MYC cohort, keeping
its mixed phosphoforms unresolved as in l09_usp36_myc. Assume
docking excludes further SCF substrate tagging and protects both
enzymes. Compare USP36 and proteasome commitment as tagged CLSPN
diverts free USP28 (PMID 16901786). No checkpoint output assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_b56a import tagged, ligase
from runs.contributions.l09_usp36_myc import MycRecovery
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Usp28Contact(InhibitorBinding):
    source = "Assume one-to-one encounters at 1/(U T) and escape at 0.5/T as for USP21."


free, docked, held, rescued, package, claspin_ub, selected, claspin = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "available_usp28", "usp28_scf_fbxw7", "usp28_scf_fbxw7_tagged_myc",
        "nucleoplasmic_rescued_myc", "usp28_released_packages", "tagged_clspn",
        "usp28_tagged_clspn", "recovered_clspn",
    )
)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional nuclear pulse of USP28."),
    degradation(free, 0.1 / T, source="Borrow 10 T idle USP7 lifetime."),
    Usp28Contact(inhibitor=free, partner=ligase, bound=docked).named("usp28_recruitment"),
    *(Access(pool=s).named("usp28_" + key + "_access") for key, s in (
        ("free", free), ("docked", docked), ("myc", held), ("clspn", selected))),
    *(part for key, enzyme, client, bound, product in (
        ("myc", docked, tagged, held, rescued), ("clspn", free, claspin_ub, selected, claspin),
    ) for part in (
        Usp28Contact(inhibitor=enzyme, partner=client, bound=bound).named("usp28_recognize_" + key),
        MycRecovery(occupied=bound, enzyme=enzyme, site=product, returned=package).named("usp28_edit_" + key),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# USP28 (UniProt Q96RU2) supplies the nucleus pool read by MycRecovery.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "USP28", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
