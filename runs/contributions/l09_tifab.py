"""Q6ZNK6. PMID 32101751 hematopoietic progenitor studies support
TIFAB regulation of USP15 activity toward MDM2. Restrict to a
conditional progenitor cohort with mobile tagged MDM2. Assume its
tag state is shared with the UBTD1 route regardless of origin. No
epithelial cadherin input required. Compare nuclear MDM2 return
with proteasome commitment at matched USP15 and tagged pulses.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ubtd1 import mobile, tagged
from runs.contributions.l09_uchl3 import Deconjugation
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TifabContact(InhibitorBinding):
    source = (
        "Assume one TIFAB per USP15 with 1 T encounter at unit "
        "inputs and 2 T residence. Select the activator-dependent "
        "fraction, leaving residual basal activity unresolved."
    )


class MdmRecovery(Deconjugation):
    source = (
        "Borrow UCHL3 dilute 1/(U T) hydrolysis, water buffered. "
        "One released tag set per MDM2, chain length unresolved. "
        "Only free USP15 retires during the pulse."
    )


usp15, tifab, active, released = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_usp15", "available_tifab", "tifab_usp15", "usp15_mdm2_tag_sets",
    )
)
parts: tuple[Component, ...] = (
    TifabContact(inhibitor=tifab, partner=usp15, bound=active),
    MdmRecovery(enzyme=active, adduct=tagged, peptide=mobile, free=released).named("usp15_mdm2"),
    Access(pool=usp15).named("usp15_access"),
    Access(pool=tagged).named("ubtd1_tagged_mdm2_access"),
    synthesis(usp15, 0 * U / T, source="Optional USP15 pulse."),
    degradation(usp15, 0.1 / T, source="Borrow UCHL3 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
