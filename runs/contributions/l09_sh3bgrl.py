"""O75368. PMID 34331014 reports SH3BGRL-assisted PFN1-STUB1
association in human cell lines. Select this protein adaptor branch
alone. No STUB1 translational input or inference of physiological
abundance from hepatocyte total 67800 copies (PMID 35579278 row 2582).
Compare thymosin handoff and CFTR tagging at fixed STUB1. Count both
complexes in STUB1 and SH3BGRL, only the ternary in PFN1 alongside
free, actin-bound, tagged, occupied and peptide units.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l01_xpo6 import free as profilin
from runs.contributions.l02_dnaja2 import ligase, donor
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ProfilinSelection(PerRecognition):
    source = (
        "Assume one adaptor per available CHIP unit and recruitment "
        "of free cytosolic PFN1 only. Borrow PER1 association and "
        "package transfer 1/(U T) and release 0.5/T. Recycle intact "
        "adaptor complex following transfer."
    )


adaptor, active, held, tagged, busy, retired = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_sh3bgrl", "sh3bgrl_chip", "sh3bgrl_chip_pfn1", "chip_tagged_pfn1",
    "proteasome_pfn1", "retired_pfn1",
))
parts: tuple[Component, ...] = (
    InhibitorBinding(inhibitor=adaptor, partner=ligase, bound=active).named("sh3bgrl_chip_binding"),
    ProfilinSelection(ligase=active, client=profilin, bound=held, package=donor, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_pfn1"),
    Process(bound=busy, free=free, products=retired).named("process_pfn1"),
    *(Access(pool=s).named("sh3bgrl_" + label + "_access") for s, label in (
        (adaptor, "free"), (active, "chip"), (profilin, "pfn1"), (held, "held"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional cytosolic adaptor cohort."),
    degradation(adaptor, 0.05 / T, source="Borrow STUB1 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# SH3BGRL (UniProt O75368, GO:0140517) supplies the cytosol pool read by InhibitorBinding.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SH3BGRL", adaptor, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
