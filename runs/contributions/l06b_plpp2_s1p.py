"""The PLPP2 outer active site also takes sphingosine-1-phosphate, and
the dephosphorylated base can no longer hold S1PR1 or S1PR3.

R-HSA-428696 (Reactome release 99, Sphingolipid catabolism) lists PLPP2
O43688 as the catalyst group for S1P dephosphorylation. Two parts of
that chemistry are already in this cell and are not reimplemented:
l11_sgpp1 dephosphorylates the cytosolic S1P pool at the ER (SGPP1,
Q9BX95), and l06_plpp3 dephosphorylates outer-leaflet S1P (PLPP3,
O14495). What is missing is the listed catalyst itself. PLPP2 is present
as an outward-facing phosphatase in l11_plpp2, but only on
phosphatidate and lysophosphatidate; its activity on S1P has no
implementation.

Which molecular form participates. The LPP family active site faces the
extracellular leaflet, which is why l06_plpp3 placed PLPP3 salvage
outside, so the form this enzyme reaches is outer-leaflet or
extracellular S1P, not the cytosolic pool the Reactome compartment
annotation names. This module therefore acts on the outer S1P pool
l06_plpp3 declares and keeps the cytosolic reaction with SGPP1, where
the ER-facing SGPP1 topology fits it. That reading of the event is a
deliberate resolution of its compartment, recorded here rather than
followed blindly.

Rate and affinity. The enzyme stock, the turnover and the competing
denominator all come from l11_plpp2: PMID 9607309 measured human PAP-2c
apparent Km of 150 and 340 micromolar for PA and LPA, which l11_plpp2
uses as a ratio against a 1 U PA midpoint with an assumed 1/T turnover
per site. No apparent Km for S1P on PLPP2 is in the supplied record, so
S1P is given the LPA ratio, borrowed on the ground that both are
single-chain amphiphiles at the same site. Measured: the two Km values
and their ratio. Borrowed: that ratio applied to S1P, and the turnover.
Assumed: the 1 U midpoint scale, as in l11_plpp2.

Stated limitation. The denominator here includes PA, LPA and S1P, so
S1P competes with the two l11_plpp2 substrates for the site. The reverse
is only partly true: l11_plpp2's own two rates keep their original
denominator, because adding a substrate field to its OuterPhosphatase
would change a class two other modules build on. Competition is
therefore one-way until that class is reworked. The effect is to
overstate total PLPP2 capacity when PA, LPA and S1P are all present;
with any one substrate supplied alone it is exact.

What another component sees. Each event moves one outer S1P to outer
sphingosine and releases one outside phosphate into the shared pool
l11_plpp2, the NaPi transporters and the ectonucleotidases all use.
S1PR1 (l08_s1pr1) and S1PR3 (l10_s1pr3) are held by S1P and not by the
base, so receptor occupancy falls, while l06_plpp3's own transbilayer
step carries the new base inward to the cytosolic sphingosine pool
shared with SPHK1 (l09_sphingosine). Dephosphorylation outside and
rephosphorylation inside is the futile cycle l06_plpp3 already compares;
this module adds the second surface enzyme to it, so the cycle no longer
depends on PLPP3 alone.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_plpp3 import outside_base, outside_s1p, phosphate
from runs.contributions.l11_plpp2 import enzyme, lpa, pa


class OuterS1pPhosphatase(Component):
    source = (
        "O43688 R-HSA-428696. Turnover, the 1 U phosphatidate midpoint "
        "and the 150/340 PA to LPA Km ratio of PMID 9607309 are reused "
        "from l11_plpp2. S1P is given the LPA ratio for want of its own "
        "value. Buffered water and no pH dependence, as in l11_plpp2. "
        "Acyl and sphingoid chain classes are not resolved. The enzyme "
        "is read and retained; only the phosphate leaves the substrate."
    )
    catalyst: Stock = reads_amount(U)
    s1p: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    pa: Stock = reads_amount(U)
    lpa: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # (150 / 340) is the PA to LPA apparent Km ratio of PMID 9607309, used
    # here for S1P as well, exactly as l11_plpp2 writes it for LPA.
    _effective = (150 / 340) * s1p
    # The 1 U term is the phosphatidate midpoint, so the denominator can
    # never empty even with every substrate at zero.
    remove_s1p = cycle(
        rate=turnover * catalyst * _effective
        / (pa + (150 / 340) * lpa + _effective + 1 * U),
        per_cycle=[move(1, s1p, base), form(1, pi)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    OuterS1pPhosphatase(catalyst=enzyme, s1p=outside_s1p, base=outside_base,
                        pa=pa, lpa=lpa, pi=phosphate).named("l06b_plpp2_s1p_hydrolysis"),
)
# No stock is declared here. The enzyme, its supply and its loss stay with
# l11_plpp2; the outer S1P, base and phosphate pools stay with l06_plpp3,
# which now publishes the ceiling on outer S1P that this second consumer
# makes necessary. Compare outer S1P clearance, S1PR1 and S1PR3 occupancy
# and recovered cytosolic sphingosine with the PLPP2 pulse on and off at
# matched outer S1P, and with PA and LPA supplied beside it.
start: dict[Stock, Quantity] = {}
