"""Q13368. At matched class IA PI3K vary clustered CADM1 tails or
MPP3 and compare PIP3 made at the contact and the kinase left for
TEK, GAB1 and PDGF receptors. The input that sets activity is the
clustered CADM1 tail: it holds MPP3, MPP3 brings DLG1, and DLG1
holds the p85 regulatory subunit with its p110. The consumer of the
product is every reader of surface PIP3. A bridged unit is one tail
and one MPP3 with its DLG1. A kinase-loaded unit adds one p85-p110.
All are returned on release, and the kinase is retained through each
PIP2 to PIP3 turnover, which costs one ATP. Epithelial contact or
spreading context, conditional on the MPP3 supply.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import pip3, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_farp1 import tails
from runs.contributions.l12_pdgfra import EffectorBinding, free as pi3k
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailBridge(TransContact):
    source = (
        "PMID 24503895 (Murakami 2014, cultured epithelial cells) "
        "trans-homophilic CADM1 forms a complex with MPP3 and DLG, "
        "which binds p85 and activates PI3K, AKT and RAC1 during "
        "spreading. No affinity is reported. Assumed: only clustered "
        "tails capture MPP3, 1:1, 1/(U T) and 2 T residence from the "
        "borrowed contact class. DLG1 has no free stock here, so it "
        "is taken as not limiting and travels in the MPP3 unit."
    )


class BridgedKinase(EffectorBinding):
    source = (
        "PMID 24503895 p85 in the CADM1, MPP3 and DLG complex. "
        "Borrowed PDGFRA recruitment of one preformed class IA PI3K "
        "at 1/(U T) with 2 T residence. No phosphotyrosine site is "
        "involved or charged here."
    )


class ContactLipidSignal(Component):
    source = (
        "PMID 24503895 PI3K activity follows complex formation, "
        "reported through AKT and RAC1 and not as a lipid rate. "
        "Borrowed class IA conversion 1/(U U T) from l06_tek for "
        "the bridged kinase only. One ATP per PIP3, water buffered."
    )
    docked: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    conversion = parameter(1 / (U * U * T), nonnegative=True)
    signal = cycle(rate=conversion * docked * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


# Owned here: the MPP3 unit and its two contact states. CADM1 tails, the
# kinase, the lipids and ATP keep their owners and policies
# (clustered_cadm1_access in l12_epb41l3, the l06_pdgfbb share on PI3K).
mpp3 = cell.stock(cytosol, "membrane_mpp3_dlg1", U)
bridged = cell.stock(cytosol, "cadm1_mpp3_dlg1", U)
loaded = cell.stock(cytosol, "cadm1_mpp3_dlg1_p85_p110", U)
parts: tuple[Component, ...] = (
    TailBridge(receptor=mpp3, sites=tails, occupied=bridged).named("l06_mpp3_cadm1_bridge"),
    BridgedKinase(site=bridged, free=pi3k, bound=loaded).named("l06_mpp3_pi3k_recruitment"),
    ContactLipidSignal(docked=loaded, lipid=pip2, product=pip3, atp=atp_c,
                       adp=adp_c).named("l06_mpp3_contact_pip3"),
    Access(pool=mpp3).named("l06_mpp3_free_access"),
    Access(pool=bridged).named("l06_mpp3_bridged_access"),
    synthesis(mpp3, 0 * U / T, source="Optional MPP3 supply. No Translation makes it yet."),
    degradation(mpp3, 0.1 / T, source="Assume 10 T free lifetime. Bridged forms protected."),
)
start: dict[Stock, Quantity] = {mpp3: 0 * U, bridged: 0 * U, loaded: 0 * U}
