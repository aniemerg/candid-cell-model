"""UPM-P20674 COX5A precursor ubiquitination by SIFI.

UniProt P20674 PTM with KCMF1 Q9P0J7, PMID 38297121 (Haakonsen 2024,
human cells): under mitochondrial import stress the COX5A precursor
is ubiquitinated in the cytosol by the SIFI ligase, UBR4 with KCMF1,
before import, and is degraded. UBR4 starts the chain and KCMF1
extends it. The wording of the entry is recalled and was not re-read
for this change.

l03_cox5a_import already makes a cytosolic COX5A precursor and sends
it through TOM, TIM23 and MPP. It had no other fate, so a precursor
that could not enter simply waited. Here the active SIFI ligase of
l09_ubr4 commits waiting precursor to the shared proteasome of
l09_turnover with one donor package, through the same saturable
ligase site that l03_sifi uses for the released DELE1 octamer.

Fate. A tagged precursor never becomes mature COX5A, so it supplies
neither complex IV assembly in l03_cox5a nor the orphan pool that
AFG3L2 clears. While TOM is free, import wins: the commitment hazard
is set twentyfold below TOM capture. When TOM entry sites are held,
as by stalled PINK1 or a precursor backlog, the precursor waits
longer and more of it is degraded. The same backlog also holds the
ligase away from DELE1, as l03_sifi describes, and the precursor
takes proteasome capacity from other clients.

Loss of mature, imported COX5A is unchanged and stays with its
owners. One donor package per chain undercounts a K48 chain.
COX5A message starts empty, so the default cell is unchanged. Niu
PMID 35579278 EV2 Tab3 row 3745: 8.16e6 copies per hepatocyte, not
mapped to U. Mathieson PMID 29449567 Data 2 row 5723, 173.009 and
163.246 h, describes the mature protein and is not applied to the
precursor. Chains translated equal waiting plus imported plus
tagged plus proteasome-bound plus products. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_turnover as p
from runs.contributions.l03_cox5a_import import precursor
from runs.contributions.l03_dele1_hri import fragment
from runs.contributions.l03_glrx5 import precursor as glrx5_precursor
from runs.contributions.l03_sifi import StressSilencing
from runs.contributions.l03_slc25a36 import precursor as polrmt_precursor
from runs.contributions.l03_tfam_promoter import precursor as tfam_precursor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_ubr4 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrecursorCommitment(StressSilencing):
    source = (
        "Assumed. Same saturable ligase site and 1 U midpoint as "
        "l03_sifi, shared with the DELE1 octamer and the TFAM, GLRX5 "
        "and POLRMT precursors. Hazard 0.05/(U T) at unit ligase and "
        "donor, a tenth of the DELE1 hazard and a twentieth of the "
        "1/(U T) TOM capture, so that import is the main fate when "
        "TOM is free. PMID 38297121 gives the substrate class and "
        "the stress dependence, no rate. Ligase retained."
    )


tagged = cell.stock(cytosol, "sifi_tagged_cox5a_precursor", U)
occupied = cell.stock(cytosol, "proteasome_cox5a_precursor", U)
products = cell.stock(cytosol, "cox5a_precursor_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    PrecursorCommitment(ligase=active, package=donor, client=precursor, waiting1=fragment,
                        waiting2=tfam_precursor, waiting3=glrx5_precursor,
                        waiting4=polrmt_precursor, tagged=tagged,
                        commitment=0.05 / (U * T)).named("l03b_sifi_cox5a_commitment"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l03b_deliver_cox5a_precursor"),
    p.Process(bound=occupied, free=p.free, products=products).named("l03b_process_cox5a_precursor"),
)
# The precursor keeps its policy with its owner in l03_cox5a_import.
# Illustrative: express COX5A with TOM sites free and then held, and
# compare mature COX5A, tagged precursor and DELE1 clearance.
start: dict[Stock, Quantity] = {tagged: 0 * U, occupied: 0 * U, products: 0 * U}
