"""Q9Y576. PMID 39113857 supports K48-directed CHCHD3 turnover in
human cell lines. Test the assumption of access to a cytosolic
myristoylated precursor only. Exclude imported MIC19 from ASB1.
R-HSA-8874907, PMID 26416881 and PMC6362269 motivate MIA import.
Compare MICOS contacts at equal input with and without ASB1.
Track one precursor through held, tagged, busy and retired or
intermediate, bridge and contact states. Matrix indexes IMS here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l02_gfer import oxidized, reduced
from runs.contributions.l03_mib import bridge
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_socs2 import ElonginExchange, pair, core, Recognition, donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mic19Import(Component):
    source = (
        "Lump TOM entry with first oxidative capture. Assume fully "
        "oxidized twin-disulfide form for assembly and one two-electron "
        "MIA40 equivalent per bond. Borrow TIM9 encounter 1/(U T) "
        "for both steps, including relay access in the second."
    )
    precursor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    first = parameter(1 / (U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=first * precursor * ox,
                  per_cycle=[move(1, precursor, intermediate), move(1, ox, red)])
    finish = cycle(rate=second * intermediate * ox,
                   per_cycle=[move(1, intermediate, ready), move(1, ox, red)], publish_extent=True)


intermediate = cell.stock(matrix, "ims_mic19_one_disulfide", U)


class Mic19Tagging(Recognition):
    source = (
        "Borrow SOCS2 Elongin BC and activated CUL5-RBX2 assembly, "
        "1 T unit capture and transfer and 2 T residence. Assume one "
        "charged package per soluble chain and full ligase recycling."
    )


adaptor, module, ligase, chain, held, tagged, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_asb1", "asb1_elobc", "crl5_asb1", "asb1_accessible_mic19", "crl5_asb1_mic19",
        "asb1_tagged_mic19", "proteasome_mic19", "mic19_peptide_units",
    )
)
parts: tuple[Component, ...] = (
    Mic19Import(precursor=chain, intermediate=intermediate, ready=bridge, ox=oxidized, red=reduced),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_mic19"),
    Process(bound=busy, free=free, products=retired).named("process_mic19"),
    Access(pool=chain).named("soluble_mic19_access"),
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("asb1_bc"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("asb1_cul5"),
    Mic19Tagging(free=ligase, client=chain, complexed=held, donor=donor, tagged=tagged),
    *(Access(pool=s).named("asb1_" + label + "_access") for s, label in (
        (adaptor, "free"), (module, "bc"), (ligase, "ligase"), (held, "held"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional cytosolic ASB1 supply."),
    degradation(adaptor, 0.1 / T, source="Borrow SOCS7 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, intermediate)}


# ASB1 (UniProt Q9Y576, GO:0061630) supplies the cytosol pool read by ElonginExchange.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ASB1", adaptor, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
