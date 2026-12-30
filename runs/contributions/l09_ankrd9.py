"""Q96BM1. PMID 30293565 human HEK293 interaction and ligase
reconstitution support ANKRD9 with Elongin B/C and CUL5 and
proteasomal targeting of IMPDH isoforms. Use soluble IMPDH1.
Do not extrapolate IMPDH2 rod dynamics to this pool. Retain the
purine module's synthesis and background loss. Compare IMP to XMP
conversion with ADSS2 use at equal nucleotide inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_ube2f import active as core
from runs.contributions.l12_impdh1 import impdh1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ImpdhRecognition(Recognition):
    source = (
        "Assume one active enzyme equivalent per ligase, inactive "
        "during docking. Use one ubiquitin package per commitment. "
        "Borrow FEM1A encounter and transfer 1/(U T), escape 0.5/T. "
        "Retain the package in product equivalents."
    )


adaptor, module, ligase, bound, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_ankrd9", "ankrd9_elob_eloc", "crl5_ankrd9", "crl5_ankrd9_impdh1",
        "tagged_impdh1", "proteasome_impdh1", "impdh1_peptide_equivalents",
    )
)
# Use the ASB9 sequential SOCS box assembly approximation, one
# ELOB-ELOC pair and one neddylated CUL5-RBX2 per competent unit.
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("ankrd9_elongins"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("ankrd9_cul5"),
    ImpdhRecognition(free=ligase, client=impdh1, complexed=bound, donor=donor, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_impdh1"),
    Process(bound=busy, free=free, products=products).named("process_impdh1"),
    *(Access(pool=s).named("ankrd9_" + key + "_access") for s, key in (
        (adaptor, "free"), (module, "bc"), (ligase, "assembled"), (bound, "bound"), (impdh1, "client"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional ANKRD9 pulse."),
    degradation(adaptor, 0.1 / T, source="Borrow ASB9 free 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# ANKRD9 (UniProt Q96BM1, GO:1990756) supplies the cytosol pool read by ElonginExchange.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ANKRD9", adaptor, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
