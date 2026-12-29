"""PMID 22002721, farnesylated Rheb-GDP structure with PDEδ
and GTP-dependent ARL2 displacement. Use nonciliary ARL2 separate
from TBCD-bound ARL2. Assume cargo released on the exchange-accessible
endomembrane enters l09_rheb.resting. No unique organelle destination
or nucleotide-selective affinity inferred.

Replace an equal resting input with distal farnesylated RHEB-GDP.
Compare Rag-dependent recruitment and INPP5E delivery as mobile
ARL2 varies. Soluble complex retains one PDE6D and RHEB-GDP.
Recycling retains carrier and ARL2-GTP, yielding one free phosphate
and ARL2-GDP. Liver RHEB totals cannot resolve distal GDP fraction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_pde6d import CiliaryDelivery, carrier, phosphate_c
from runs.contributions.l09_rheb import resting
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndomembraneRelease(CiliaryDelivery):
    source = (
        "Borrow the l01_pde6d 1 T unit capture, displacement and "
        "recycling scales for cytoplasmic cargo. Assume rapid "
        "membrane sampling and an effective ARL2 hydrolysis step "
        "after release. Exclude renewed loading in this short pulse."
    )


distal, soluble, switch, recycling, inactive = states = tuple(cell.stock(cytosol, name, U) for name in (
    "distal_farnesyl_rheb_gdp", "pde6d_rheb_gdp", "mobile_arl2_gtp",
    "arl2_gtp_pde6d", "mobile_arl2_gdp",
))
parts: tuple[Component, ...] = (
    EndomembraneRelease(cargo=distal, carrier=carrier, loaded=soluble, switch=switch,
                        delivered=resting, recycling=recycling, inactive=inactive, pi=phosphate_c),
    # KRAS release in l11_kras_pde6d spends the same mobile ARL2-GTP. Its carrier and
    # ARL2 return through the recycle step above.
    Access(pool=switch).named("mobile_arl2_gtp_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
