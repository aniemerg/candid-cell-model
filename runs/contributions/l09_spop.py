"""One replacement pool for cytosolic KLHL5 and nuclear SPOP ligases.

CPX-2300 roster (inferred): one set contains two CUL3–RBX1 arms.
Count SPOP in competent receptor sets, leaving O43791(0) unresolved.
Treat freely available sets as activation-ready, with neddylation implicit.
The KEAP1 cohort with explicit activation has its own committed scaffolds.
Active ligases retire intact. They do not also return their cores.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l09_sphingosine as sk, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_polr1a import donor as nuclear_donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CoreExchange(Component):
    source = (
        "Assume exchange of idle paired equivalents between compartments, "
        "without requiring cotransport of the two arms. Use symmetric "
        "1 T transit, comparable to the assembly time at unit inputs."
    )
    cyt: Stock = reads_amount(U)
    nuc: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    inward = flow(source=cyt, target=nuc, rate=entry * cyt)
    outward = flow(source=nuc, target=cyt, rate=exit_rate * nuc)


class Assembly(Component):
    source = (
        "CPX-2300 and CPX-8063 Complex properties. One competent adaptor "
        "set recruits two arms, represented by one paired set. Assume "
        "irreversible commitment over the pulse, mean 1 T at 1 U core."
    )
    core: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * core * adaptor,
        per_cycle=[spend(1, core), spend(1, adaptor), form(1, active)],
        publish_extent=True,
    )


class Tagging(Component):
    source = (
        "CPX-2300 GO:0061630. Assume one precharged donor package per "
        "client and 1 T mean commitment at unit ligase and donor. Chain "
        "length, multivalency and avidity are pooled in this coefficient."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(
        rate=transfer * ligase * donor * client,
        per_cycle=[spend(1, donor), spend(1, client), form(1, tagged)],
        publish_extent=True,
    )


core_c = cell.stock(cytosol, "paired_cul3_rbx1", U)
core_n = cell.stock(nucleus, "paired_cul3_rbx1", U)
adaptor = cell.stock(nucleus, "available_spop_sets", U)
active = cell.stock(nucleus, "active_crl3_spop", U)
client = cell.stock(nucleus, "daxx", U)
tagged = cell.stock(nucleus, "tagged_daxx", U)
occupied = cell.stock(nucleus, "proteasome_daxx", U)
products = cell.stock(nucleus, "daxx_peptide_equivalents", U)
nuclear_slots = cell.stock(nucleus, "free_proteasome_capacity", U)
exchange = CoreExchange(cyt=core_c, nuc=core_n)
klhl5 = Assembly(core=core_c, adaptor=sk.adaptor, active=sk.ligase).named("assemble_klhl5")
assembly = Assembly(core=core_n, adaptor=adaptor, active=active).named("assemble_spop")
# PMID 16524876, cellular Daxx ubiquitination and proteasomal loss.
# Pool nuclear E2 packages with POLR1A. Borrow compartment-local service
# rates from cytosolic clients. Do not move tagged DAXX across the envelope.
tagging = Tagging(ligase=active, donor=nuclear_donor, client=client, tagged=tagged).named("tag_daxx")
delivery = Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_daxx")
processing = p.Process(bound=occupied, free=nuclear_slots, products=products).named("process_daxx")
parts: tuple[Component, ...] = (
    exchange, klhl5, assembly, tagging, delivery, processing,
    *(p.Access(pool=s).named(name) for s, name in (
        (core_c, "cul3_cyt_access"), (core_n, "cul3_nuc_access"),
        (nuclear_donor, "nuclear_donor_access"), (nuclear_slots, "nuclear_slot_access"),
        # SPOPL pairing in l09_spopl_heterodimer takes the same sets as the
        # assembly above, so the adaptor pool needs one shared policy.
        (adaptor, "spop_sets_access"),
    )),
    synthesis(core_c, 0.2 * U / T, source="Assume delivery for two 0.1 U/T adaptor streams."),
    synthesis(adaptor, 0.1 * U / T, source="Assume equal SPOP and KLHL5 renewal."),
    degradation(active, 0.1 / T, source="Borrow assembled KLHL5 lifetime of 10 T."),
)
# Illustrative matched core and adaptor pulse, and a separate conserved
# nuclear service pool with balanced replacement implicit over the pulse.
start: dict[Stock, Quantity] = {
    core_c: 0.5 * U, core_n: 0.5 * U, adaptor: 1 * U, active: 0 * U,
    client: 1 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U, nuclear_slots: 0.5 * U,
}
