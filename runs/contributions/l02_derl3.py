"""Q96Q80 PMID 16449189. Mammalian Derlin-3 associates with
EDEM and supports glycoprotein ERAD. Select an EDEM1-associated
subset of the trimmed lectin cohort. Rebinding after processing,
handoff to HRD1 and timing of DERL3 exit are assumptions. Compare
OS9 occupancy and UBE2G2 demand at fixed glycoprotein input. Each
docked client retains EDEM1, a DERL3 site and HRD1 until release
or first ubiquitin transfer. Count EDEM1 in both bound states.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_os9 import client
from runs.contributions import l09_derl2 as der, l10_edem3 as edem
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EdemRetention(MatrixContact):
    source = "Borrow 1/(U T) recognition and 0.5/T escape for a post-trimming encounter."


class DerlinThreePriming(der.LectinPriming):
    source = (
        "Borrow DERL2 unit-stock 1 T recruitment and AUP1-assisted "
        "transfer, with 2 T residence before escape. Keep shared "
        "ubiquitin extension and extraction after priming."
    )


site, bound, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_derl3_sites", "er_edem1_trimmed_glycoprotein", "er_derl3_edem1_hrd1_client",
))
parts: tuple[Component, ...] = (
    EdemRetention(receptor=edem.one, matrix=client, bound=bound),
    DerlinThreePriming(client=bound, lectin=edem.one, ligase=der.active, channel=site, held=held,
                       adaptor=der.aup1, donor=der.charged, empty=der.idle, tagged=der.stages[1]),
    Access(pool=site).named("derl3_site_access"),
    Access(pool=bound).named("edem1_post_trim_access"),
    Access(pool=held).named("derl3_complex_access"),
    synthesis(site, 0 * U / T, source="Optional induced DERL3 delivery."),
    degradation(site, 0.1 / T, source="Borrow free DERL2 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
