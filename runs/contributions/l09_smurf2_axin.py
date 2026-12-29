"""SMURF2 also marks Axin at Lys505, and that one is for the proteasome.

R-HSA-4641129 (Reactome release 99, Degradation of AXIN): AXIN is
ubiquitinated by SMURF2, citing PMID 20858899 (Kim and Jho 2010, J Biol
Chem): expressing SMURF2 lowers Axin and raises its ubiquitination, shRNA
against it blocks that, mass spectrometry places the site at Lys505, the
K505R mutant resists degradation, and knocking the ligase down raises Axin
and lowers beta-catenin/TCF reporter activity.

l09_smurf2_smad3 introduced the SMURF2 cohort for its non-degradative mark
on SMAD3. Give it this second, degradative client: the mobile Axin of
l06_cdk14, which tankyrase also ribosylates in l07_tnks and which the LRP6
signalosome and the destruction complex of l12_apc_axin draw on. One charged
UBE2D package of l09_uba1 commits it and the shared proteasome digests it.

So Axin now has a ligase-driven fate beside the PAR route, the two SMURF2
clients compete for one ligase and for charged E2, and less Axin leaves less
destruction complex, which raises beta-catenin, the direction the reporter
showed. SMURF2 starts at zero, so the default cell is unchanged.

Lys505 is not a separate state here: the cell counts Axin, so one mark
stands for the chain at that site. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_smurf2_smad3 import ligase
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba1 import charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxinTagging(Component):
    source = (
        "R-HSA-4641129 with PMID 20858899 for the ligase, the site and the "
        "degradative fate. No rate is reported. Use the same 1/(U T) "
        "transfer at unit charged donor that l09_smurf2_smad3 assumes for "
        "this ligase, so its two clients differ only in abundance, and the "
        "l09_erad 0.5/(U T) proteasome encounter. The ligase is retained."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * client * donor / (1 * U),
                per_cycle=[move(1, client, tagged), move(1, donor, discharged)],
                publish_extent=True)


tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "smurf2_tagged_axin", "proteasome_axin", "axin_peptide_equivalents",
    )
)
# Mobile Axin, the ligase, the donor, the discharged E2 and the proteasome
# keep their declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    AxinTagging(ligase=ligase, client=axin, donor=charged, discharged=e2,
                tagged=tagged).named("l09_smurf2_tags_axin"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_axin"),
    Process(bound=busy, free=free, products=products).named("l09_process_axin"),
    Access(pool=tagged).named("l09_smurf2_tagged_axin_access"),
)
# Each tagged or proteasome-bound unit counts one Axin with its ubiquitin
# package until the peptides are counted.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, busy, products)}
