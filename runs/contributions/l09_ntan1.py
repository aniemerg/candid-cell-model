"""Q96AB6 RHEA:50676. PMID 21375249 supports human NTAN1
specificity for N-terminal Asn. PMC10115844 motivates ATE1 transfer
to acidic termini. Use the shared ATE1, charged Arg-tRNA and UBR1
but keep the Asp cohort distinct from l12_ntaq1 glutamyl clients.
Compare throughput for the two precursors with limited USE1 loading.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l12_ntaq1 as q, l09_ubr1 as r
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AsnProcessing(q.TerminalProcessing):
    source = (
        "Borrow NTAQ1 unit deamidation and arginylation scales "
        "for accessible Asn and resulting Asp. Release one NH4+, "
        "buffer H+ and water. Assume equal accessibility after "
        "arginylation to the same UBR1–USE1 pathway."
    )


active, client, acidic, modified, tagged, occupied, products = (
    cell.stock(cytosol, name, U) for name in (
        "active_ntan1", "n_terminal_asn_client", "n_terminal_asp_client",
        "arginylated_asp_client", "tagged_arginylated_asp_client",
        "proteasome_arginylated_asp_client", "arginylated_asp_client_peptides",
    )
)
chain = tuple(cell.stock(cytosol, f"ubr1_arg_asp_client_ub_{i}", U) for i in range(5))
route = AsnProcessing(amidase=active, transferase=q.ate1, client=client, acidic=acidic,
                      modified=modified, donor=q.charged, released=q.free, nitrogen=q.ammonium)
parts: tuple[Component, ...] = (
    route,
    r.ArgRecognition(ligase=r.active, client=modified, bound=chain[0], finished=chain[-1],
                     tagged=tagged).named("ubr1_arg_asp"),
    *(r.Use1Transfer(client=chain[i], product=chain[i+1], donor=r.charged, empty=r.use1)
      .named(f"ubr1_asp_transfer_{i+1}") for i in range(4)),
    r.Access(pool=chain[0]).named("ubr1_asp_access"),
    r.Delivery(extracted=tagged, available=r.free, occupied=occupied).named("deliver_arg_asp"),
    r.Process(bound=occupied, free=r.free, products=products).named("process_arg_asp"),
    synthesis(active, 0.05 * U / T, source="Match NTAQ1 assumed steady supply."),
    degradation(active, 0.05 / T, source="Borrow 20 T NTAQ1 lifetime."),
)
# Count each chain state once toward UBR1 and client and by index
# toward Ub. Modified and all descendants carry one donor arginine.
start: dict[Stock, Quantity] = {
    active: 1 * U, **{s: 0 * U for s in (client, acidic, modified, *chain, tagged, occupied, products)},
}


# NTAN1 (UniProt Q96AB6, RHEA:50676) supplies the cytosol pool read by AsnProcessing.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NTAN1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
