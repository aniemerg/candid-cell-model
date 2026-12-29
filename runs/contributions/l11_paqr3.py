"""At fixed ER export compare mature SREBP1 and LDLR translation
across Golgi PAQR3 supply. Count anchored in SCAP, precursor and
PAQR3 totals. Both first-cut routes return one SCAP and transfer
one N-terminal equivalent to the same MBTPS2-accessible pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l07_srebf1 import scap
from runs.contributions.l07_srebp1_release import s1p, membrane
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_insig1 import golgi1
from runs.protein_turnover import degradation, synthesis


class AnchoredProcessing(Component):
    source = (
        "Q6TCH7 PMID 26311497 PAQR3 anchoring of SCAP-SREBP at "
        "the Golgi and enhanced processing. Select the SREBP1 cohort "
        "after COPII arrival. Assume one scaffold site, 1 T unit "
        "encounter and 2 T release. Test twice the l07_srebp1_release "
        "site-one cleavage rate for better protease access. No change "
        "to second cut or carrier return. Assume buffered water."
    )
    scaffold: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * scaffold * precursor,
                    per_cycle=[move(1, precursor, anchored), spend(1, scaffold)])
    detach = cycle(rate=release * anchored,
                   per_cycle=[move(1, anchored, precursor), form(1, scaffold)])
    process = cycle(rate=cleavage * protease * anchored,
                    per_cycle=[move(1, anchored, product), form(1, scaffold), form(1, carrier)],
                    publish_extent=True)


scaffold = golgi_stock("available_paqr3")
anchored = golgi_stock("paqr3_scap_srebp1")
parts: tuple[Component, ...] = (
    AnchoredProcessing(scaffold=scaffold, precursor=golgi1, anchored=anchored,
                       protease=s1p, product=membrane, carrier=scap),
    Access(pool=golgi1).named("golgi_srebp1_capture"),
    Access(pool=scaffold).named("paqr3_access"),
    Access(pool=anchored).named("paqr3_processing"),
    synthesis(scaffold, 0 * U / T, source="Optional Golgi-localized PAQR3 pulse."),
    degradation(scaffold, 0.1 / T, source="Borrow MBTPS1 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, anchored: 0 * U}
