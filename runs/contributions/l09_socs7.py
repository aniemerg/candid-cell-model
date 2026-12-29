"""O14512. PMC3851519 Fig 5 supports phosphorylation-dependent
Dab1 clearance by SOCS7 and CUL5 in mammalian models. PMC3416185
distinguishes Crk and SOCS recruitment sites. Treat l01_dab1
phospho as Crk-competent, then add one effective SOCS-site phosphate
while unoccupied. Resolve a turnover-directed cohort competing
with Crk, without assuming overlapping recognition motifs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dab1 import phospho, kinase, sites, atp_c, adp_c
from runs.contributions.l09_socs2 import ElonginExchange, pair, core, Recognition, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Dab1Commitment(Component):
    source = (
        "Borrow l01_dab1 1 T SFK transfer at unit ATP and kinase. "
        "Assume stable second mark and 1 T release after tagging. "
        "Return one reelin-engaged site. Track both phosphates "
        "through retired DAB1. One donor package per client."
    )
    kinase: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * first * atp,
                 per_cycle=[move(1, first, second), move(1, atp, adp)])
    detach = cycle(rate=release * tagged,
                   per_cycle=[move(1, tagged, detached), form(1, site)])


adaptor, module, ligase, second, held, tagged, detached, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_socs7", "socs7_elobc", "crl5_socs7", "receptor_dab1_2p",
        "crl5_socs7_receptor_dab1", "receptor_tagged_dab1", "tagged_dab1",
        "proteasome_dab1", "retired_dab1",
    )
)
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("socs7_bc"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("socs7_cul5"),
    Dab1Commitment(kinase=kinase, first=phospho, second=second, atp=atp_c, adp=adp_c,
                   tagged=tagged, site=sites, detached=detached),
    Recognition(free=ligase, client=second, complexed=held, donor=donor, tagged=tagged).named("socs7_dab1"),
    Delivery(extracted=detached, available=free, occupied=busy).named("deliver_dab1"),
    Process(bound=busy, free=free, products=retired).named("process_dab1"),
    *(Access(pool=p).named("socs7_" + label + "_access") for p, label in (
        (adaptor, "free"), (module, "bc"), (ligase, "ligase"), (held, "held"), (phospho, "dab1"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional neuronal SOCS7 pulse."),
    degradation(adaptor, 0.1 / T, source="Borrow 10 T unbound lifetime from FBXO32."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
