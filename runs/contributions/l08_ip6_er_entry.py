"""R-HSA-1855164. Cytosolic InsP6 reaches the ER lumen where MINPP1 sits.

PMID 9923613 (Caffrey 1999): human and rat MINPP1 carry ER
targeting, so the enzyme is in the lumen while its substrates are
made in the cytosol. PMID 33257696 (Ucuncu 2020, human cells):
MINPP1 prevents intracellular accumulation of InsP6. The enzyme
therefore sees cellular InsP6 in living cells. Reactome writes the
crossing as a transport step with no carrier.

l03_ippk and the kinases around it keep InsP6 in the cytosol, and
l10_minpp1 works on a separately supplied lumenal pulse. Both
files say no crossing is inferred. Join them with one effective
step. Cytosolic InsP6 falls and ER InsP6 rises one for one.

The delivered InsP6 is used by MINPP1 in l10_minpp1, which removes
the 3-phosphate. The released lumenal phosphate drives glucose
6-phosphate exchange through G6PT in l06_minpp1. On the cytosolic
side IP6K1, IP6K2, IP6K3 and PPIP5K draw the same InsP6, so lumenal
entry competes with pyrophosphate synthesis.

No carrier is known. That is an unknown, not a zero. The step is
first order in cytosolic InsP6 with no protein stock, and should be
replaced when a carrier is identified. Return of the lower
inositol phosphates to the cytosol is a separate event and is not
included, so the ring stays in the lumen here.

Compare cytosolic InsP6, InsP7 and ER phosphate at equal IPPK
across this entry rate, including zero. Total InsP6 adds the
lumenal amount. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, flow, parameter, reads_amount, U
from runs.contributions.l10_minpp1 import ip6 as er_ip6
from runs.contributions.l10_nudt4 import ip6 as cytosolic_ip6


class LumenalEntry(Component):
    source = (
        "PMID 33257696 for access of ER MINPP1 to cellular InsP6. "
        "No rate, carrier or driving force is measured. Assume "
        "0.05/T, one twentieth of the unit kinase and phosphatase "
        "steps on this pool, so the lumen is a minor sink. One way, "
        "no saturation, no energy cost assigned."
    )
    cytosolic: Stock = reads_amount(U)
    lumenal: Stock = reads_amount(U)
    entry = parameter(0.05 / T, nonnegative=True)
    enter = flow(source=cytosolic, target=lumenal, rate=entry * cytosolic, publish_total=True)


parts: tuple[Component, ...] = (
    LumenalEntry(cytosolic=cytosolic_ip6, lumenal=er_ip6).named("l08_ip6_er_entry"),
)
start: dict[Stock, Quantity] = {}
