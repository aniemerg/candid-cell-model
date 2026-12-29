"""UPM-P48047. ATP5PO precursor: import to the matrix, or SIFI and the proteasome.

UniProt P48047 PTM (PMID 38297121, Haakonsen et al. 2024, human
cells): under mitochondrial stress the ATP5PO (OSCP) precursor is
ubiquitinated in the cytoplasm by the SIFI complex before import and
is degraded. UBR4 starts the chain and KCMF1 extends or branches it.

l03_atp5po follows free imported OSCP in the matrix, where it either
joins the head and stalk complement of ATP synthase or is taken by
LONP1, but nothing delivered it. Here a cytosolic precursor crosses
TOM, TIM23 and the PAM motor and is cleaved by MPP through the shared
matrix_delivery route of l03_tfam_import, arriving as free OSCP. A
precursor still waiting for an entry site is also a client of the
active UBR4-KCMF1 ligase of l09_ubr4, with the commitment law of
l03_cs_import, and a tagged chain goes to the shared proteasome.

Another component sees OSCP supply to the stalk reservation, and so
complete head and stalk complements, depend on entry sites, TIM23
slots, the motor and MPP, and shrink when import stalls instead of
catching up later. Two proteases now bracket the same chain: SIFI
and the proteasome before import, LONP1 after. Precursor made equals
free, reserved and LONP1-bound OSCP plus import intermediates plus
tagged, proteasome-bound and digested chains. The precursor is an
optional pulse and starts at zero, like the free OSCP cohort it
feeds, so the default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_turnover as p
from runs.contributions.l03_atp5po import free
from runs.contributions.l03_cs_import import PrecursorCommitment
from runs.contributions.l03_dele1_hri import fragment
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_ubr4 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class OscpCommitment(PrecursorCommitment):
    source = (
        "PMID 38297121, qualitative. No rate is taken from it. Same "
        "assumed 0.05/T at unit ligase and donor package as for the "
        "citrate synthase precursor, against 1/T capture by a free "
        "entry site. One donor package per chain. Ligase retained."
    )


precursor = cell.stock(cytosol, "atp5po_precursor", U)
tagged = cell.stock(cytosol, "sifi_tagged_atp5po_precursor", U)
occupied = cell.stock(cytosol, "proteasome_atp5po_precursor", U)
products = cell.stock(cytosol, "atp5po_precursor_peptides", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("atp5po", precursor, free)
parts += (
    synthesis(precursor, 0 * U / T, source="Optional precursor pulse, matching the optional free OSCP cohort."),
    p.Access(pool=precursor).named("l03_atp5po_precursor_access"),
    OscpCommitment(ligase=active, package=donor, client=precursor, rival=fragment,
                   tagged=tagged).named("l03_sifi_atp5po_precursor_commitment"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l03_deliver_atp5po_precursor"),
    p.Process(bound=occupied, free=p.free, products=products).named("l03_process_atp5po_precursor"),
)
# Illustrative: pulse 1 U precursor with and without free entry sites
# and compare completed head and stalk complements and LONP1 uptake.
start.update({precursor: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U})
