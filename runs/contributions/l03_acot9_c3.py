"""MAR03799 RHEA:40104. Select matrix ACOT9 Q9Y305 from the
candidate list. PMID 23864032 reports a C3/C4 activity peak for
mouse ACOT9. Assume low joint substrate occupancy and reuse the
active enzyme and lifetime proxy in l03_acot9. Propionylcarnitine
already allocates shared propionyl-CoA.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_acot9 import ButyrateRelease, active, coa, nadh
from runs.contributions.l03_acss3 import acid, propionyl


class PropionateRelease(ButyrateRelease):
    source = (
        "Borrow the illustrative C4 slope of 1/(U T) for C3, "
        "including CoA and NADH inhibition at unit midpoints. "
        "Buffer water and protons."
    )


route = PropionateRelease(enzyme=active, thioester=propionyl, free=coa, reduced=nadh, acid=acid)
parts: tuple[Component, ...] = (route,)
# At matched odd-chain input vary ACSS3. Each hydrolysis withholds
# one C3 from PCC and frees one CoA. Returning it through ACSS3
# preserves carbon and total CoA but costs ATP to AMP plus PPi.
start: dict[Stock, Quantity] = {}
