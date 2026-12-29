"""Compare optional TK1 sites at fixed NT5C and DCTD input.
Recovered dUMP feeds TYMS and competes with renewed NT5C hydrolysis.
One pass around this loop retains deoxyuridine equivalents and costs
one ATP to ADP and phosphate.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_dctd import ThymidineKinaseStep
from runs.contributions.l01_mthfr import dump
from runs.contributions.l06_nt5c import durd
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_cnt3 import kinase


class DeoxyuridineSalvage(ThymidineKinaseStep):
    source = (
        "P04183 RHEA:28207 Human-GEM MAR04641. Reuse l11_cnt3 active "
        "cytosolic sites and their turnover. In the dilute nucleoside "
        "limit assume the thymidine coefficient 1/(U² T) for dUrd "
        "as well. No fitted preference or saturation. Mg and H+ buffered."
    )


route = DeoxyuridineSalvage(enzyme=kinase, substrate=durd, product=dump, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
