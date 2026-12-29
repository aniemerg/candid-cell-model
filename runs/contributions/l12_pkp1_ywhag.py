"""PMID 29678907 reports *reduced* PKP1 incorporation with
14-3-3 gamma in keratinocytes. Follow the experimental direction.
PMID 10747098 supports PKP1 recruitment of desmosomal components
and interactions with DSP and keratins. Select DSC1a plaques in
differentiating epidermis. Model the accessible pS155 pulse only,
assuming the exposed phosphoprotein retains some plaque affinity.

Vary gamma at fixed phospho-PKP1 and monitor total keratin retention
and desmoplakin recycling. Count one PKP1 and phosphate throughout,
two gamma chains in masked, one DSC1a:JUP:DSP and one keratin site
in retained. No inference of macroscopic adhesion strength.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_mitf_ywha import AdapterBinding, gamma
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dsc1a import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlaqueRetention(BAF45Binding):
    source = (
        "Assume PKP1 must leave before plaque disengagement. Borrow "
        "DSC1a 1/(U T) capture and 0.4/T release, and MITF gamma "
        "dimer encounter 1/(U T) and release 0.5/T for masking."
    )


free, masked, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "pkp1_ps155", "pkp1_ps155_ywhag_pair", "dsc1a_jup_dsp_keratin_pkp1_ps155",
))
parts: tuple[Component, ...] = (
    AdapterBinding(factor=free, vacant=gamma, bound=masked).named("pkp1_cytosol_retention"),
    PlaqueRetention(scaffold=attached, partner=free, assembled=retained,
                    release=0.4 / T).named("pkp1_plaque_retention"),
    Access(pool=free).named("pkp1_ps155_access"),
    Access(pool=attached).named("dsc1a_keratin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
