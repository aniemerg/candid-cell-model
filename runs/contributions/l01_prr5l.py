"""RFFL-dependent loss of recruitable PRR5L.

Q6MZQ0. PMID 22609986 reports RFFL-dependent K48-linked
polyubiquitination and loss of PRR5L in human cells. Select the
accessible fraction before incorporation into mTORC2. Do not
remove entire kinase complexes or infer loss of AKT marking from
a change in PKC-delta substrate preference.

Vary active RFFL at fixed mobile PRR5L. Compare remaining recruitable
protein and WNK4 delivery through the shared proteasome. Count mobile,
tagged, busy and peptide states toward PRR5L. Each busy state occupies
one service slot. Count one precharged donor package per tagged client,
with chain recycling outside this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RfflTransfer(Tagging):
    source = (
        "Use shared dilute ligase scale 1/(U² T), with E2 loading "
        "implicit in finite donor sets. Assume no rescue after tagging."
    )


rffl, mobile, tagged, busy, products = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "accessible_active_rffl", "available_prr5l", "prr5l_k48_tagged",
        "proteasome_prr5l", "prr5l_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    synthesis(rffl, 0 * U / T, source="Optional active RFFL supply."),
    degradation(rffl, 0.1 / T, source="Borrow 10 T active lifetime from KLHL3 sets."),
    synthesis(mobile, 0 * U / T, source="Optional newly accessible PRR5L."),
    RfflTransfer(ligase=rffl, donor=donor, client=mobile, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_prr5l"),
    Process(bound=busy, free=free, products=products).named("process_prr5l"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# RFFL (UniProt Q8WZ73) supplies the cytosol pool read by RfflTransfer.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RFFL", rffl, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
