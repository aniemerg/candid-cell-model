"""At equal FADS1 input compare phospholipid acylation with free
arachidonate oxidation. Each hydrolysis preserves one C20:4
chain and frees one CoA. A full ACSL4 activation and ACOT7 return
uses one ATP, releasing AMP and PPi.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l06_acsl4 import acyl, acid, coa
from runs.contributions.l03_acot7 import LongAcylHydrolysis, active


class ArachidonoylHydrolysis(LongAcylHydrolysis):
    source = (
        "MAR00410 RHEA:40152. Forwood et al. PNAS 2007 Fig 4c "
        "mouse Acot7 C20:4-CoA activity supports this substrate. "
        "Assign human O00154 cytosolic sites the C16 comparison "
        "midpoint 1 U and maximum 1/T. Use low total acyl load. "
        "Water and protons buffered."
    )


parts: tuple[Component, ...] = (
    ArachidonoylHydrolysis(enzyme=active, ester=acyl, acid=acid, free=coa),
)
start: dict[Stock, Quantity] = {}
