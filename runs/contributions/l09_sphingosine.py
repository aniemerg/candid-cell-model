"""A distinguishable pulse of SK1 draws ATP until tagged for disposal.

R03 CPX-8063 Description and roster (inferred 2:2:2) motivate an assembled
CRL3–KLHL5 dimer as the active unit. PMID 31652307 followed preformed SK1
in an inducible expression system and implicated KLHL5 in normal turnover.
Use a pulse or set sk1_supply.rate for ongoing expression. No background
SK1 abundance is inferred. All times and amounts are illustrative.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SK1Commitment(Component):
    source = (
        "PMID 31652307. Treat tagging as immediate loss of usable kinase "
        "followed by delayed proteasomal processing. Pool charged donors "
        "with FEM1A, one package per commitment. Assume a 2 T lifetime "
        "at 1 U ligase and donor, comparable to the 4 T pulse window."
    )
    ligase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    commit = cycle(
        rate=transfer * ligase * kinase * donor,
        per_cycle=[spend(1, kinase), spend(1, donor), form(1, tagged)],
        publish_extent=True,
    )


class Phosphorylation(Component):
    source = (
        "UniProt Q9NYA1 catalytic activity and cofactor. Cytosol-accessible "
        "sphingosine, buffered protons and Mg. Low-substrate approximation "
        "with one turnover per T at 1 U each of lipid and ATP. No S1P export."
    )
    kinase: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * kinase * lipid * atp,
        per_cycle=[spend(1, lipid), spend(1, atp), form(1, product), form(1, adp)],
        publish_extent=True,
    )


ligase = cell.stock(cytosol, "active_crl3_klhl5", U)
adaptor = cell.stock(cytosol, "available_klhl5_dimers", U)
sk1 = cell.stock(cytosol, "active_sphk1", U)
tagged = cell.stock(cytosol, "tagged_sphk1", U)
occupied = cell.stock(cytosol, "proteasome_sphk1", U)
products = cell.stock(cytosol, "sphk1_peptide_equivalents", U)
lipid = cell.stock(cytosol, "sphingosine", U)
s1p = cell.stock(cytosol, "sphingosine_1_phosphate", U)
# l09_spop assembles new active ligase from this supply and shared CUL3.
supply = synthesis(adaptor, 0.1 * U / T, source="Redirect former ligase input to adaptor dimers.")
loss = degradation(ligase, 0.1 / T, source="Synthetic 10 T lifetime as for CRL2.")
sk1_supply = synthesis(sk1, 0 * U / T, source="Optional pulse cohort, expression off after pulse.")
tagging = SK1Commitment(ligase=ligase, kinase=sk1, donor=donor, tagged=tagged)
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_sk1")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_sk1")
kinase = Phosphorylation(kinase=sk1, lipid=lipid, product=s1p, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    supply, loss, sk1_supply, tagging, delivery, processing, kinase,
    p.Access(pool=donor).named("cytosolic_ubiquitin_package_access"),
    # l05_sphkap holds active kinase, a second draw beside tagging.
    p.Access(pool=sk1).named("active_sphk1_access"),
)
# No pulse in reference, one synthetic lipid unit accessible.
start: dict[Stock, Quantity] = {
    ligase: 1 * U, adaptor: 0 * U, sk1: 0 * U, tagged: 0 * U, occupied: 0 * U,
    products: 0 * U, lipid: 1 * U, s1p: 0 * U,
}
