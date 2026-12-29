"""Return some lathosterol to zymostenol when SC5D clearance slows.

The existing NSDHL route owns forward EBP flux and enzyme turnover.
Gross forward minus reverse gives net isomerization. Count both sterols
once, plus 7-DHC and cholesterol before their downstream consumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l02_sc5d import lathosterol
from runs.contributions.l10_nsdhl import alcohol, ebp, route


class SterolBackflux(Component):
    source = (
        "Q15125 RHEA:15281. PMID 12133002 purified human sterol "
        "8-isomerase, measured reversible Delta8 to Delta7 equilibrium "
        "ratio 14 for zymosterol. Borrow ratio for the side-chain "
        "saturated pair as a hypothesis at equal ER activities. The "
        "4.47 micromolar Km in PMID 20615952 concerns an epoxide in "
        "the AEBS assay and is inapplicable. Match l10_nsdhl unsaturated "
        "forward coefficient. Allow one lathosterol pool/T, twice the "
        "SC5D reference demand."
    )
    enzyme: Stock = reads_amount(U)
    delta7: Stock = reads_amount(U)
    delta8: Stock = reads_amount(U)
    ratio = parameter(14, within=(0.01, 1000))
    limit = parameter(1 / T, nonnegative=True)
    access = share(delta7, capacity=limit * delta7, grant=proportional)
    reverse = flow(source=delta7, target=delta8,
                   rate=route.rearrangement * enzyme * delta7 / ratio, publish_total=True)


backflux = SterolBackflux(enzyme=ebp, delta7=lathosterol, delta8=alcohol)
parts: tuple[Component, ...] = (backflux,)
start: dict[Stock, Quantity] = {}
