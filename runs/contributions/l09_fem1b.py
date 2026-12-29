"""PMID 34562363. Supply reduced FNIP1 under permissive zinc
conditions. Assume free molecules retain HSP90 cochaperone competence
and become protected from FEM1B upon capture. Do not target FNIP2
or already assembled GAP. Compare RagC hydrolysis and SLBP lifetime
at fixed FEM1B supply. Include HSP90-held and additional FLCN GAP
in FNIP1 balance alongside tagged, busy and peptide equivalents.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_fnip2 import FolliculinPass, client, empty, gap, atp_c, adp_c, phosphate_c
from runs.contributions.l06_slbp_fem1b import active
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Fnip1Maturation(FolliculinPass):
    source = (
        "PMID 27353360, FNIP cochaperones and FLCN stability. Borrow "
        "FNIP2 one-dimer pass with one ATP and 2 T cycle at unit ATP. "
        "Assume one extra FNIP1 FLCN pair joins the lysosomal GAP pool."
    )


class Fnip1Capture(Recognition):
    source = (
        "Select the zinc-competent encounter. Treat zinc as buffered. "
        "Borrow SLBP 1 T capture at unit FEM1B, 2 T escape, and one "
        "charged package per commitment. Rates are illustrative."
    )


fnip, held, bound, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "reduced_fnip1", "hsp90_fnip1_flcn", "fem1b_fnip1",
        "tagged_fnip1", "proteasome_fnip1", "fnip1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    Fnip1Maturation(scaffold=fnip, client=client, dimer=empty, held=held,
                    product=gap, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Fnip1Capture(free=active, client=fnip, complexed=bound, donor=donor, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_fnip1"),
    Process(bound=busy, free=free, products=products).named("process_fnip1"),
    Access(pool=client).named("flcn_client_access"),
    Access(pool=fnip).named("fnip1_access"),
    Access(pool=bound).named("fem1b_fnip1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fnip, held, bound, tagged, busy, products)}
