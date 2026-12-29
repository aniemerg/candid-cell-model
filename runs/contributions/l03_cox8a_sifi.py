"""UPM-P10176. Waiting COX8A precursor is tagged by SIFI and degraded.

UniProt P10176 PTM (PMID 38297121, Haakonsen et al. 2024, human
cells): under mitochondrial stress the COX8A precursor is
ubiquitinated in the cytoplasm by the SIFI complex before import and
is degraded. UBR4 starts the chain and KCMF1 extends or branches it.

l03_cox6c translates the COX8A precursor and passes it through a TOM
entry site to the inner membrane, where it joins the MT-CO2 module.
A precursor that found no free site simply waited. Here the waiting
precursor is also a client of the active UBR4-KCMF1 ligase of
l09_ubr4, with the commitment law l03_cs_import uses for citrate
synthase, and a tagged chain goes to the shared proteasome.

Another component sees less COX8A reach the MT-CO2 module, and so
fewer assembly-competent oxidase units from l03_cox6c, when entry
sites are occupied or lost, instead of a backlog that imports later.
The ligase site is shared with the DELE1 octamer. The tagged form
differs from the original pool only in fate. Precursor made equals
inserted, TOM-bound, waiting, tagged, proteasome-bound and digested
chains. The COX8A message starts at zero in l03_cox6c, so the default
cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_turnover as p
from runs.contributions.l03_cox6c import precursor8
from runs.contributions.l03_cs_import import PrecursorCommitment
from runs.contributions.l03_dele1_hri import fragment
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_ubr4 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cox8aCommitment(PrecursorCommitment):
    source = (
        "PMID 38297121, qualitative. No rate is taken from it. Same "
        "assumed 0.05/T at unit ligase and donor package as for the "
        "citrate synthase precursor, against 1/T capture by a free "
        "entry site. One donor package per chain. Ligase retained."
    )


tagged = cell.stock(cytosol, "sifi_tagged_cox8a_precursor", U)
occupied = cell.stock(cytosol, "proteasome_cox8a_precursor", U)
products = cell.stock(cytosol, "cox8a_precursor_peptides", U)
parts: tuple[Component, ...] = (
    Cox8aCommitment(ligase=active, package=donor, client=precursor8, rival=fragment,
                    tagged=tagged).named("l03_sifi_cox8a_precursor_commitment"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l03_deliver_cox8a_precursor"),
    p.Process(bound=occupied, free=p.free, products=products).named("l03_process_cox8a_precursor"),
)
# The precursor keeps its policy in l03_cox6c. Illustrative: translate a
# COX8A cohort while a PINK1 or TOMM40 pulse holds the entry sites and
# compare completed MT-CO2 modules with and without active ligase.
start: dict[Stock, Quantity] = {tagged: 0 * U, occupied: 0 * U, products: 0 * U}
