"""Q9NWX5. PMID 34164402 supports CUL5-ASB6 targeting p62
in cultured cells. Restrict to soluble chains. At fixed p62 pulse,
compare aggregate recruitment against proteasome processing. Count
two chains for each free or cargo-associated cluster in downstream
branches and one per monomer, held, tagged, busy or retired unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_sqstm1 import receptor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_socs2 import ElonginExchange, pair, core, Recognition, donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class P62Exchange(Component):
    source = (
        "PMC4627259 supports PB1-mediated polymerization. Approximate "
        "one free functional unit by a minimal two-chain oligomer. "
        "Assume reversible exchange on the SQSTM1 patch binding scale, "
        "1/(U T) for pairing and 0.5/T for separation."
    )
    cluster: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    split = cycle(rate=release * cluster, per_cycle=[spend(1, cluster), form(2, chain)])
    join = cycle(rate=binding * chain * chain, per_cycle=[spend(2, chain), form(1, cluster)])


class P62Tagging(Recognition):
    source = (
        "Borrow SOCS2 Elongin BC and activated CUL5-RBX2 assembly, "
        "1 T unit capture and transfer and 2 T residence. Assume one "
        "charged package per soluble chain and full ligase recycling."
    )


adaptor, module, ligase, chain, held, tagged, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_asb6", "asb6_elobc", "crl5_asb6", "asb6_accessible_sqstm1", "crl5_asb6_sqstm1",
        "asb6_tagged_sqstm1", "proteasome_sqstm1", "sqstm1_peptide_units",
    )
)
parts: tuple[Component, ...] = (
    P62Exchange(cluster=receptor, chain=chain),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_sqstm1"),
    Process(bound=busy, free=free, products=retired).named("process_sqstm1"),
    Access(pool=chain).named("soluble_sqstm1_access"),
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("asb6_bc"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("asb6_cul5"),
    P62Tagging(free=ligase, client=chain, complexed=held, donor=donor, tagged=tagged),
    *(Access(pool=s).named("asb6_" + label + "_access") for s, label in (
        (adaptor, "free"), (module, "bc"), (ligase, "ligase"), (held, "held"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional cytosolic ASB6 supply."),
    degradation(adaptor, 0.1 / T, source="Borrow SOCS7 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# ASB6 (UniProt Q9NWX5, GO:0016567) supplies the cytosol pool read by ElonginExchange.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ASB6", adaptor, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
