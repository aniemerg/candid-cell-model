"""R-HSA-5658424. PMID 23661552 links CUL3-KBTBD7 to
neurofibromin ubiquitination. Use only the optional unlocalized
KBTBD7-containing assembly already tracked for TIAM1. Presence
of KBTBD6 in this cohort is a model choice, not an NF1 requirement.
Assume a turnover-permissive pulse with SPRED-bound NF1 protected.
Existing NF1 supply and background loss remain with l01_spred2.
Compare NRAS hydrolysis and GABARAP recruitment at fixed ligase.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_spred2 import nf1
from runs.contributions.l09_kbtbd7 import active, donor
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeurofibrominCapture(Recognition):
    source = (
        "Borrow TIAM1 capture and transfer 1/(U T) each with 0.5/T "
        "escape. Count one mobile NF1 per bound ligase and one charged "
        "chain package per commitment, retaining both Kelch partners."
    )


held, tagged, busy, products = (cell.stock(cytosol, name, U) for name in (
    "kbtbd7_crl3_nf1", "tagged_nf1", "proteasome_nf1", "nf1_peptide_equivalents"))
parts: tuple[Component, ...] = (
    NeurofibrominCapture(free=active, client=nf1, complexed=held, donor=donor, tagged=tagged),
    Access(pool=held).named("kbtbd7_nf1_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_nf1"),
    Process(bound=busy, free=free, products=products).named("process_nf1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, tagged, busy, products)}
