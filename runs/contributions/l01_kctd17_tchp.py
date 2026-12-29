"""PMID 25270598. In cells entering quiescence, removal of
mother-centriolar trichoplein lowers Aurora A activity and enables
axoneme extension. Compare KIF7 occupancy and use of delivered
tubulin with varied KCTD17. Supply prospective sites instead of
the corresponding l12_kif7 tip input. Count TCHP through encounter,
tag, proteasome and fragments. Each local complex holds one AURKA.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_fbxl7 import client
from runs.contributions.l09_kctd17 import ligase, PerRecognition, donor, Delivery, Process, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kif7 import tip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentrioleAurora(SkaPairing):
    source = (
        "Use residual available AURKA at mitotic exit. One TCHP "
        "contact maintains one active kinase until dissociation. "
        "Assume 1/(U T) association, 2 T residence and ligase access "
        "only to free TCHP. Omit explicit activation-loop chemistry."
    )


class AxonemeLicense(Component):
    source = (
        "Approximate net relief of kinase-dependent inhibition by "
        "a 1 U half-effect of local active complex. Resolve no specific "
        "kinase substrate. Assume 1 T undelayed mean wait for the "
        "first accessible end. No polymer until l12_kif7 addition."
    )
    local: Stock = reads_amount(U)
    prospective: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    delay = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    permit = flow(source=prospective, target=ready,
                  rate=delay * prospective * half / (half + local), publish_total=True)


tchp, local, bound, tagged, busy, fragments = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mother_centriole_tchp", "tchp_aurka", "kctd17_tchp", "tagged_tchp",
    "proteasome_tchp", "tchp_peptide_equivalents",
))
prospective = cell.stock(cilium, "prospective_primary_extension_sites", U)
# Reuse the PHLPP2 branch's one precharged donor package per
# commitment and common proteasome residence. No new CUL3 supply.
parts: tuple[Component, ...] = (
    CentrioleAurora(first=tchp, second=client, pair=local),
    Access(pool=tchp).named("tchp_access"),
    Access(pool=bound).named("kctd17_tchp_access"),
    PerRecognition(ligase=ligase, client=tchp, bound=bound, package=donor, tagged=tagged).named("tag_tchp"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_tchp"),
    Process(bound=busy, free=free, products=fragments).named("process_tchp"),
    AxonemeLicense(local=local, prospective=prospective, ready=tip),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, prospective)}
