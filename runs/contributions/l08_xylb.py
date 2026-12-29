"""Human XYLB substrate saturation on the l01_dcxr pentose route.

O75191 RHEA:10964. PMID 23179721 human recombinant enzyme, coupled
photometric assay, D-xylulose Km 24 ± 3 micromolar, kcat 35 ± 5/s.
Use 0.24 U at the existing pentose scale 0.1 mM/U. No s-to-T conversion.
Retain the original low-substrate slope and ATP dependence, because
enzyme amount calibration and physiological ATP saturation are unresolved.
"""
from cellmodel import Component, Quantity, Stock, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_dcxr import d_xylulose, route, xylb
from runs.contributions.l10_exchange import atp_c


class XyluloseSaturation(Component):
    source = (
        "Cap the existing mass-action request by its value times "
        "Km/(Km + substrate). This gives the measured substrate half "
        "point at fixed ATP. XYLB is included once in the ceiling, "
        "with the same parameter as the request. No second conversion."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    km = parameter(0.24 * U, within=(0.001, 1000))
    _request = route.phosphorylation * enzyme * substrate * atp
    access = share(substrate, capacity=_request * km / (km + substrate), grant=proportional)


# Compare D-xylulose pulses above and below Km at two XYLB abundances.
# Follow RPEL1 and count one ATP converted to ADP per new pentose phosphate.
limit = XyluloseSaturation(enzyme=xylb, substrate=d_xylulose, atp=atp_c)
parts: tuple[Component, ...] = (limit,)
start: dict[Stock, Quantity] = {}
